import os
import re
import shutil
import subprocess
import sys
import threading
import types
from os.path import dirname, expandvars, isdir, isfile
from os.path import join as opj
from pathlib import Path
from typing import Dict, Iterable, Optional, Generator, Union, TYPE_CHECKING, Sequence, List, Type, Callable, TypeVar
from typing_extensions import TypeAlias, ParamSpec
import atexit
from importlib.util import find_spec
import functools
from contextvars import ContextVar
from contextlib import contextmanager

from scm.plams.core.logging import get_logger
from scm.plams.core.errors import FileError, MissingOptionalPackageError
from scm.plams.core.settings import Settings, ConfigSettings

if TYPE_CHECKING:
    from scm.plams.core.jobmanager import JobManager
    from scm.plams.core.basejob import Job
    from scm.plams.mol.molecule import Molecule

JobDict: TypeAlias = Dict[str, Union["Job", "JobDict"]]
T = TypeVar("T")
P = ParamSpec("P")

# N.B. configuration used to be controlled solely through the global variable 'config'
# but this has been refactored to allow config to be scoped to a specific context, through use of a context manager 'config_context'.
# For backwards compatibility, config must always refer to the global top-level context object,
# and 'get_context' should be used whenever the context-specific config is required.
config = ConfigSettings()
_config: ContextVar[ConfigSettings] = ContextVar("_config")


@contextmanager
def config_context() -> Generator[ConfigSettings, None, None]:
    """
    Enter a context with a ``config`` specific only to the current context.

    The global ``config`` will be copied into a new |ConfigSettings|, which can then be modified independently of the global instance.

    The ``config`` for this context can be retrieved using the function :func:`get_config`.

    .. note::

        Starting a new thread creates a new context, so the context configuration will not automatically be used in the new thread.
        To copy over the parent thread context to the new thread, instead use :class:`~scm.plams.core.threading_utils.ContextAwareThread`

    .. code:: python

        >>> with config_context() as cfg:
        >>>     cfg.log.stdout = 0
        >>>     print(f"Stdout logging inside context disabled: {get_config().log.stdout == 0}")
        >>> print(f"Stdout logging outside context disabled: {get_config().log.stdout == 0}")
            Stdout logging inside context disabled: True
            Stdout logging outside context disabled: False

    :return: copy of the global ``config`` instance in a new |ConfigSettings|
    """
    cfg: ConfigSettings = get_config().copy()
    token = _config.set(cfg)
    try:
        yield cfg
    finally:
        _config.reset(token)


def get_config() -> ConfigSettings:
    """
    Get the |ConfigSettings| for the current code context.

    This will be the configuration used within a :func:`config_context` context, or otherwise the global ``config``.

    :return: |ConfigSettings| that should be used in the current code context
    """
    try:
        return _config.get()
    except LookupError:
        return config


__all__ = [
    "init",
    "finish",
    "log",
    "load",
    "load_all",
    "delete_job",
    "add_to_class",
    "add_to_instance",
    "requires_optional_package",
    "config",
    "get_config",
    "config_context",
    "read_molecules",
    "read_all_molecules_in_xyz_file",
    "jobs_in_directory",
]

# ===========================================================================

_logger = get_logger("plams")


def log(message: str, level: int = 0) -> None:
    """
    Log a *message* with verbosity *level*.

    Logs are printed independently to the text logfile (a file called ``logfile`` in the main working folder) and to the standard output.
    If *level* is equal or lower than verbosity (defined by ``config.log.file`` or ``config.log.stdout``) the message is printed.
    By convention in PLAMS, level should be between 0-7, with 0 indicating no logging and 7 indicating the most verbose logging.
    Date and/or time can be added based on ``config.log.date`` and ``config.log.time``.
    All logging activity is thread safe.
    """
    cfg = get_config()
    if cfg.init and cfg._check_initialized("log"):
        logfile = cfg.default_jobmanager.logfile if cfg._check_initialized("default_jobmanager") else None
        _logger.configure(cfg.log.stdout, cfg.log.file, logfile, cfg.log.date, cfg.log.time)
    else:
        # By default write to stdout with level 3
        _logger.configure(3)
    _logger.log(message, level)


# ===========================================================================


def _init() -> None:
    """
    Internal initialisation of the config settings, which should only be called once.
    This finishes setup of the config settings, adding any settings from a plams_defaults file, any slurm settings, and marking the settings as initialised.
    It also attempts to import the dill package and logs a warning if this was unsuccessful.
    """

    try:
        import dill  # noqa F401
    except ImportError:
        log(
            "WARNING: importing dill package failed. Falling back to the default pickle module. Expect problems with pickling",
            1,
        )

    _load_defaults_file()

    cfg = get_config()
    cfg.slurm = _init_slurm() if "SLURM_JOB_ID" in os.environ else None
    cfg.init = True


def _load_defaults_file() -> Optional[str]:
    """
    Searches for a raw python defaults file and executes it to apply settings to the global config.
    The defaults file is specified either by the ``$PLAMSDEFAULTS`` environment variable,
    the path ``$AMSHOME/scripting/scm/plams/plams_defaults``, or the path ``../plams_defaults`` relative to the current file.

    Note that this is a legacy functionality which is no longer encouraged but still used.

    :return: path of the defaults file used to populate the global config
    """
    if "PLAMSDEFAULTS" in os.environ and isfile(expandvars("$PLAMSDEFAULTS")):
        defaults = expandvars("$PLAMSDEFAULTS")
    elif "AMSHOME" in os.environ and isfile(opj(expandvars("$AMSHOME"), "scripting", "scm", "plams", "plams_defaults")):
        defaults = opj(expandvars("$AMSHOME"), "scripting", "scm", "plams", "plams_defaults")
    else:
        defaults = opj(dirname(dirname(__file__)), "plams_defaults")
    if isfile(defaults):
        with open(defaults) as f:
            config = get_config()  # noqa: F841
            exec(compile(f.read(), defaults, "exec"))
        return defaults
    else:
        return None


def _init_slurm() -> Optional[Settings]:
    """
    If PLAMS is running under Slurm, query some information about the batch system and set up the environment for the PLAMS/Slurm integration
    """
    ret = Settings()
    if "SLURM_JOB_ID" not in os.environ:
        log("Slurm setup aborted: SLURM_JOB_ID is not set")
        return None
    try:
        srun = subprocess.run(["srun", "--version"], stdout=subprocess.PIPE, timeout=60)
    except subprocess.TimeoutExpired:
        log("Slurm setup failed: timeout for srun --version")
        return None
    if srun.returncode != 0:
        log("Slurm setup failed: srun --version exited with non-zero return code")
        return None
    try:
        ret.slurm_version = srun.stdout.decode().split()[1].split(".")
        int(ret.slurm_version[0])
        int(ret.slurm_version[1])
    except Exception:
        log("Slurm setup failed: could not determine Slurm version")
        return None
    if int(ret.slurm_version[0]) < 15:
        log("Slurm setup failed: Slurm version >=15 is required for Slurm/PLAMS integration")
        return None
    if "SLURM_TASKS_PER_NODE" not in os.environ:
        log("Slurm setup failed: SLURM_TASKS_PER_NODE is not set")
        return None
    ret.tasks_per_node = []
    for tasks in os.environ["SLURM_TASKS_PER_NODE"].split(","):
        try:
            if "(" in tasks:
                tasks, _, num_nodes = tasks.partition("(")
                num_nodes = num_nodes[1:-1]
                ret.tasks_per_node += [int(tasks)] * int(num_nodes)
            else:
                ret.tasks_per_node.append(int(tasks))
        except Exception:
            log("Slurm setup failed: can not determine the number of tasks per node")
            return None
    ret.tasks_per_node.sort(reverse=True)

    # General setup of the environment when running under SLURM.
    os.environ["SCM_SRUN_OPTIONS"] = "-m block:block:block,NoPack --use-min-nodes"
    # There was a change in the behaviour of the srun --exclusive flag in Slurm 20.11.
    # Newer versions should use --exact instead, see: https://www.nsc.liu.se/support/batch-jobs/slurm/20.11/
    if int(ret.slurm_version[0]) >= 21 or (int(ret.slurm_version[0]) == 20 and int(ret.slurm_version[1]) >= 11):
        os.environ["SCM_SRUN_OPTIONS"] += " --exact"
    else:
        os.environ["SCM_SRUN_OPTIONS"] += " --exclusive"
    # With hyperthreading and one task per core as the cluster's default (CR_ONE_TASK_PER_CORE), such a step counts
    # hardware threads and gets half the cores it needs, but its tasks are still bound one per core: two tasks then
    # share one hardware thread. Passing the job's own limit to the step avoids this.
    # srun reads SLURM_NTASKS_PER_CORE itself, but Slurm only sets it if the job was submitted with --ntasks-per-core.
    if "SLURM_NTASKS_PER_CORE" not in os.environ:
        try:
            squeue = subprocess.run(
                ["squeue", "-h", "-j", os.environ["SLURM_JOB_ID"], "-O", "NTPerCore"],
                stdout=subprocess.PIPE,
                timeout=60,
            )
            ntasks_per_core = squeue.stdout.decode().split()[0]
        except Exception:
            ntasks_per_core = "*"
        if ntasks_per_core.isdigit():  # "*" for a job without a limit
            os.environ["SCM_SRUN_OPTIONS"] += f" --ntasks-per-core={ntasks_per_core}"

    return ret


# Initial call to finish set up of config
_init()


def init(
    path: Optional[str] = None,
    folder: Optional[str] = None,
    config_settings: Optional[Dict] = None,
    quiet: bool = False,
    use_existing_folder: bool = False,
) -> None:
    """
    Initialize PLAMS environment. Set up the global ``config`` and its default |JobManager|.

    This function only needs to be called to override default values on the global ``config``, without interacting with it directly.
    For example, both of the following approaches are equivalent:

    .. code-block:: python

        # Call to init
        init(path="my/path", folder="my_folder", config_settings=my_settings)

        # Direct modification of config
        config.update(my_settings) # direct modification of config
        config.default_jobmanager = JobManager(config.jobmanager, "my/path", "my_folder")

    .. note::
        A call to ``init()`` with no arguments is therefore a no-op, and is not required. It will however force initialisation of the lazy default |JobManager|.
        This is in contrast to AMS2024 and earlier versions, where this function had to be called before any other PLAMS command could be executed.

    :param path: for the default |JobManager|
    :param folder: for the default |JobManager|
    :param use_existing_folder: for the default |JobManager|
    :param config_settings: |Settings| to update config with - these will overwrite any existing items
    :param quiet: do not log header with information about the PLAMS environment
    """
    cfg = get_config()
    if cfg.init and cfg._explicit_init:
        return

    # Build the config settings via:
    # * (Re)Initialise config with default values
    # * Update with any values from a PLAMS defaults file
    # * Update with any settings passed to the method
    cfg.update(ConfigSettings())
    defaults_file = _load_defaults_file()
    cfg.update(config_settings or {})

    from scm.plams.core.jobmanager import JobManager

    cfg.default_jobmanager = JobManager(cfg.jobmanager, path, folder, use_existing_folder)

    cfg.slurm = _init_slurm() if "SLURM_JOB_ID" in os.environ else None

    if not quiet:
        log(f"Running PLAMS located in {dirname(dirname(__file__))}", 5)
        log(
            f"Using Python {sys.version_info[0]}.{sys.version_info[1]}.{sys.version_info[2]} located in {sys.executable}",
            5,
        )
        if defaults_file is not None:
            log(f"PLAMS defaults were loaded from {defaults_file}", 5)
        log("PLAMS environment initialized", 5)
        log(f"PLAMS working folder: {cfg.default_jobmanager.workdir}", 1)

    cfg.init = True
    cfg._explicit_init = True


# ===========================================================================


def _finish() -> None:
    """
    Internal clean up of the PLAMS environment, which will be called at the end of the script.
    """
    cfg = get_config()
    if not cfg.init:
        return

    for thread in threading.enumerate():
        if thread.name == "plamsthread":
            thread.join()

    # Only clean the default lazy job manager if it has been initialised
    # as otherwise accessing it will create an empty workdir
    if cfg._check_initialized("default_jobmanager"):
        cfg.default_jobmanager._clean()

        if cfg.erase_workdir is True:
            from scm.plams.core.logging import LogManager

            # Close all loggers which have files in the directory to be erased
            workdir = os.path.abspath(cfg.default_jobmanager.workdir)
            for logger in LogManager._loggers.values():
                if (logfile := logger.logfile) is not None:
                    try:
                        if os.path.commonpath([workdir]) == os.path.commonpath([workdir, os.path.abspath(logfile)]):
                            logger.close()
                    except ValueError:
                        pass

            shutil.rmtree(cfg.default_jobmanager.workdir)

    cfg.init = False


def finish(otherJM: Optional[Iterable["JobManager"]] = None) -> None:
    """
    Clean up the PLAMS environment. This can be explicitly called for |cleaning| to take place.
    If you used some other job managers than just the default one, they need to be passed as *otherJM*.

    A call is registered to be performed at exit, which will perform cleaning for the default job manager.

    .. note::
        A call to ``finish()`` with no arguments once at the end of a script is therefore a no-op, and is not required.
        This is in contrast to AMS2024 and earlier versions, where this function had to be called at the end of a script for |cleaning| to take place.

    :param otherJM: additional job managers used in a workflow to be cleaned
    """
    if not get_config().init:
        return

    _finish()

    if otherJM:
        for jm in otherJM:
            jm._clean()

    log("PLAMS environment cleaned up successfully", 5)
    log("PLAMS run finished. Goodbye", 3)


# Register call to _finish on workflow end
atexit.register(_finish)
atexit.register(_logger.close)


# ===========================================================================


def load(filename: str) -> Optional["Job"]:
    """Load previously saved job from ``.dill`` file. This is just a shortcut for |load_job| method of the default |JobManager| ``config.default_jobmanager``."""
    return get_config().default_jobmanager.load_job(filename)


# ===========================================================================


def load_all(path: str, jobmanager: Optional["JobManager"] = None) -> JobDict:
    """Load all jobs from *path*.

    This function works as multiple executions of |load_job|. It searches for ``.dill`` files inside the directory given by *path*, yet not directly in it, but one level deeper. In other words, all files matching ``path/*/*.dill`` are used. That way a path to the main working folder of a previously run script can be used to import all the jobs run by that script.

    In case of partially failed |MultiJob| instances (some children jobs finished successfully, but not all) the function will search for ``.dill`` files in children folders. That means, if ``path/[multijobname]/`` contains some subfolders (for children jobs) but does not contail a ``.dill`` file (the |MultiJob| was not fully successful), it will look into these subfolders. This behavior is recursive up to any folder tree depth.

    The purpose of this function is to provide a quick way of restarting a script. Loading all successful jobs from the previous run prevents double work and allows the new execution of the script to proceed directly to the place where the previous execution failed.

    Jobs are loaded using default job manager stored in ``config.default_jobmanager``. If you wish to use a different one you can pass it as *jobmanager* argument of this function.

    Returned value is a dictionary containing all loaded jobs as values and absolute paths to ``.dill`` files as keys.
    """
    jm = jobmanager or get_config().default_jobmanager
    loaded_jobs: JobDict = {}
    for foldername in filter(lambda x: isdir(opj(path, x)), os.listdir(path)):
        maybedill = opj(path, foldername, foldername + ".dill")
        if isfile(maybedill):
            job = jm.load_job(maybedill)
            if job:
                loaded_jobs[os.path.abspath(maybedill)] = job
        else:
            loaded_jobs.update(load_all(path=opj(path, foldername), jobmanager=jm))
    return loaded_jobs


# ===========================================================================


def delete_job(job: "Job") -> None:
    """Remove *job* from its corresponding |JobManager| and delete the job folder from the disk. Mark *job* as 'deleted'."""
    # wrapper around the method, for backwards compatibility
    job.delete()


# ===========================================================================


def read_molecules(folder: str, formats: Optional[Sequence[str]] = None) -> Dict[str, "Molecule"]:
    """Read all molecules from *folder*.

    Read all the files present in *folder* with extensions compatible with :meth:`Molecule.read<scm.plams.mol.molecule.Molecule.read>`. Returned value is a dictionary with keys being molecule names (filename without extension) and values being |Molecule| instances.

    The optional argument *formats* can be used to narrow down the search to files with specified extensions::

        molecules = read_molecules('mymols', formats=['xyz', 'pdb'])
    """
    from scm.plams.mol.molecule import Molecule

    extensions = formats or list(Molecule._readformat.keys())
    is_valid = lambda x: isfile(opj(folder, x)) and any([x.endswith("." + ext) for ext in extensions])
    filenames = filter(is_valid, os.listdir(folder))
    ret = {}
    for f in filenames:
        m = Molecule(opj(folder, f))
        ret[m.properties.name] = m
    return ret


# ===========================================================================


def read_all_molecules_in_xyz_file(filename: str) -> List["Molecule"]:
    """The .xyz format allows to store multiple geometries on a single file (such file is essentially a concatenated series of xyz files)

    This function returns a *list* of all molecules found in the file *filename*

    *filename*: path (absolute or relative to the current working directory) to the xyz file.
    """
    from scm.plams.mol.molecule import Molecule

    mols = []
    with open(filename, "r") as f:
        while True:
            try:
                mol = Molecule()
                mol.readxyz(f)
                mols.append(mol)
            except FileError:
                break
    return mols


# ===========================================================================


def add_to_class(classname: Type) -> Callable:
    """Add decorated function as a method to the whole class *classname*.

    The decorated function should follow a method-like syntax, with the first argument ``self`` that references the class instance.
    Example usage::

        @add_to_class(ADFResults)
        def get_energy(self):
            return self.readkf('Energy', 'Bond Energy')

    After executing the above code all instances of ``ADFResults`` in the current script (even the ones created beforehand) are enriched with ``get_energy`` method that can be invoked by::

        someadfresults.get_energy()

    The added method is accessible also from subclasses of *classname* so ``@add_to_class(Results)`` in the above example will work too.

    If *classname* is |Results| or any of its subclasses, the added method will be wrapped with the thread safety guard (see |parallel|).

    .. deprecated:: 2026.101
        The decorator ``add_to_class`` will be removed in a future release. Use a standalone function or a subclass instead.
    """
    from scm.plams.core.results import ApplyRestrict, _restrict
    import warnings

    warnings.warn(
        "Decorator 'add_to_class' is deprecated and will be removed in a future release. Please use a standalone function or a subclass instead.",
        DeprecationWarning,
    )

    def decorator(func: Callable) -> None:
        if isinstance(classname, ApplyRestrict):
            func = _restrict(func)
        setattr(classname, func.__name__, func)

    return decorator


# ===========================================================================


def add_to_instance(instance: object) -> Callable:
    """Add decorated function as a method to one particular *instance*.

    The decorated function should follow a method-like syntax, with the first argument ``self`` that references the class instance.
    Example usage::

        results = myjob.run()

        @add_to_instance(results)
        def get_energy(self):
            return self.readkf('Energy', 'Bond Energy')

        results.get_energy()

    The added method is accessible only for that one particular instance and it overrides any methods with the same name defined on a class level (in original class' source) or added with :func:`add_to_class` decorator.

    If *instance* is an instance of |Results| or any of its subclasses, the added method will be wrapped with the thread safety guard (see |parallel|).
    """
    from scm.plams.core.results import Results, _restrict

    def decorator(func: Callable) -> None:
        if isinstance(instance, Results):
            func = _restrict(func)
        func = types.MethodType(func, instance)
        setattr(instance, func.__func__.__name__, func)

    return decorator


# ===========================================================================


def requires_optional_package(
    package_name: str, os_name: Optional[str] = None
) -> Callable[[Callable[P, T]], Callable[P, T]]:
    """
    Ensures a given package is available before running a function, otherwise raises an ImportError.
    This can be used to check for optional dependencies which are required for specific functionality.
    :param package_name: name of the required package
    :param os_name: name of the os that this package must be specified on, if omitted defaults to all os
    """

    def decorator(func: Callable[P, T]) -> Callable[P, T]:
        @functools.wraps(func)
        def wrapper(*args: P.args, **kwargs: P.kwargs) -> T:
            if (os_name is None or os.name == os_name) and find_spec(package_name) is None:
                raise MissingOptionalPackageError(package_name)
            return func(*args, **kwargs)

        return wrapper

    return decorator


# ===========================================================================


def parse_heredoc(bash_input: str, heredoc_delimit: str = "eor") -> str:
    """Take a string and isolate the content of a bash-style `Here Document`_.

    The input string, *bash_input*, is returned unaltered if no heredoc block is found.
    If multiple heredoc blocks are present only the first one is returned.

    An example bash input file for ADF:

    .. code:: bash

        #!/bin/bash

        $AMSBIN/adf << eor
        ATOMS
            1.H  0.0  0.0  0.0
            2.H  1.0  0.0  0.0
        END

        BASIS
            type TZ2P
        END

        XC
            GGA BP86
        END
        eor

        echo "Job finished"

    The matching :func:`parse_heredoc` output:

    .. code:: python

        >>> filename: str = ...  # The bash input file
        >>> with open(filename, 'r') as f:
        ...     output = parse_heredoc(f.read())

        >>> print(output)
        ATOMS
            1.H  0.0  0.0  0.0
            2.H  1.0  0.0  0.0
        END

        BASIS
            type TZ2P
        END

        XC
            GGA BP86
        END

    .. _`Here Document`: https://en.wikipedia.org/wiki/Here_document

    """
    # Find the start of the heredoc block
    start_pattern = rf"<<(-)?(\s+)?{heredoc_delimit}"
    start_heredoc = re.search(start_pattern, bash_input)
    if not start_heredoc:
        return bash_input

    # Find the end of the heredoc block
    end_pattern = rf"\n(\s+)?{heredoc_delimit}(\s+)?\n"
    end_heredoc = re.search(end_pattern, bash_input)

    # Prepare the slices
    if end_heredoc:
        i, j = start_heredoc.end(), end_heredoc.start()
    else:
        err = f"parse_heredoc: failed to find the final '{heredoc_delimit}' delimiter"
        raise ValueError(err)

    # Grab heredoced block and parse it
    _, ret = bash_input[i:j].split("\n", maxsplit=1)
    return ret


# ===========================================================================

_dir_for_jobs: ContextVar[Optional[Path]] = ContextVar("_dir_for_jobs", default=None)


@contextmanager
def jobs_in_directory(path: Union[str, os.PathLike]) -> Generator[Path, None, None]:
    """
    Enter a context which uses a directory with the given path when running new Jobs.
    The provided path is always relative to the :attr:`~scm.plams.core.jobmanager.JobManager.workdir`.

    A |Job| run within this context will have its input and results files stored within the job directory in this directory.

    Note that:
        * For a |MultiJob|, this will apply to the job directory of the top-most parent |MultiJob|
        * The directory is not created until a job is run in this context
        * Heriarchies of directories can be created by nesting a context within another
        * The absolute path of the directory is returned on entering the context, which assumes the default |JobManager| is used. If another job manager is used within the context, the actual directory will be relative to its ``workdir``.

    .. code:: python

         >>> with jobs_in_directory("GeometryOptimization") as go_dir:
         >>>     with jobs_in_directory("DFTB"):
         >>>        job1.run()
         >>>     with jobs_in_directory("ML/M3GNet"):
         >>>        job2.run()
         >>>     print(go_dir)
         >>>     print(job1.path)
         >>>     print(job2.path)
            path/plams_workdir/GeometryOptimization
            path/plams_workdir/GeometryOptimization/DFTB/job1
            path/plams_workdir/GeometryOptimization/ML/M3GNet/job2

    .. note::

        Starting a new thread creates a new context, so the context configuration will not automatically be used in the new thread.
        To copy over the parent thread context to the new thread, instead use :class:`~scm.plams.core.threading_utils.ContextAwareThread`

    :param path: path of the run directory relative to the :attr:`~scm.plams.core.jobmanager.JobManager.workdir`
    :returns: absolute path of the directory, assuming the default |JobManager| is used
    """
    current_dir = _get_dir_for_jobs()
    rel_dir = Path(path)
    if current_dir:
        rel_dir = current_dir / rel_dir
    token = _dir_for_jobs.set(rel_dir)
    try:
        yield get_config().default_jobmanager.current_dir_for_jobs
    finally:
        _dir_for_jobs.reset(token)


def _get_dir_for_jobs() -> Optional[Path]:
    """
    Gets the current directory which jobs will be run in, if set.
    This is assumed to be relative the ``workdir`` of the |JobManager|.

    :return: relative path of current directory in which to run jobs, or ``None`` if not set
    """
    return _dir_for_jobs.get()
