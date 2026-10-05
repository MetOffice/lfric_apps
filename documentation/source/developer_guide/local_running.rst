.. -----------------------------------------------------------------------------
    (c) Crown copyright Met Office. All rights reserved.
    The file LICENCE, distributed with this code, contains details of the terms
    under which the code may be used.
   -----------------------------------------------------------------------------

Running LFRic Apps from the Command Line
========================================

Introduction
------------

When debugging an application, it is often useful to run a specific
configuration directly from the command line rather than through a suite.
This approach offers several advantages:

#. Jobs typically start much faster because there is no need to initialise the
   suite environment.
#. Although suites can usually be simplified to focus on a particular task,
   command-line execution allows you to run an even smaller subset of the
   workflow using pre-built meshes and configuration files.
#. As discussed above (in :ref:`command line builds <command_line_builds>`), it
   is possible to perform incremental builds from the command line (all suite
   builds are full builds). After the initial full build, all subsequent builds
   are typically much faster.

This leads to a quicker turnaround and considerably shortens the debugging
cycle:

#. Run the application.
#. Examine the results.
#. Modify the code.
#. Rebuild the executable.
#. Re-run the application.
#. Examine the results.
#. ... Repeat as required.

Run from the Command Line
-------------------------

To run a configuration from the command line, first execute that
configuration within a suite. You will then need:

#. **An executable**

   To build your own executable locally, follow the
   :ref:`command_line_builds`.

   Alternatively, copy the executable used by the suite from the
   ``output/bin`` directory within the suite's ``$HOME/cylc-run``
   directory.

   .. note::

      If you are rebuilding the application and want to reproduce the suite
      run exactly, you must use the same PSyclone optimisation scripts that
      were used when the suite executable was created.

#. **A configuration**

   Copy the directory containing the configuration you want to run from the
   suite's ``work`` directory under ``$HOME/cylc-run``. Place the copied
   directory in the root of your application working copy and, if desired,
   rename it.

``cd`` into the copied configuration directory and run:

.. code-block:: shell

   ../bin/<application> configuration.nml

where ``<application>`` is the name of the application executable, for
example ``lfric_atm`` or ``gungho_model``.

.. note::

   The copied configuration directory will often contain symbolic links to
   files within the original ``cylc-run`` directory. If suite housekeeping
   is performed, or if ``cylc clean`` is run, those files may be removed.

   In addition:

   * ``iodef.xml`` commonly references XML files stored within the suite's
     ``cylc-run`` directory.
   * ``configuration.nml`` may reference files located within
     ``cylc-run``.
   * Checkpoint stem names often point to locations under the suite's
     ``share`` directory.

   If you intend to run the configuration independently for an extended
   period, consider copying any required files out of ``cylc-run`` to
   avoid losing access to them later.

Parallel and Multi-Core Execution
---------------------------------

Many suite jobs run across multiple processes or cores. If your workstation
does not have sufficient resources to run the job locally, you will need to
submit it to a larger system managed by a workload manager such as Slurm or
PBS.

.. tab-set::

   .. tab-item:: Slurm

      .. code-block:: shell

         #!/bin/bash -l
         #SBATCH --job-name=lfric
         #SBATCH --output=job.out
         #SBATCH --error=job.err
         #SBATCH --time=5:00
         #SBATCH --export=NONE
         #SBATCH --mem-per-cpu=3G
         #SBATCH --ntasks=6
         #SBATCH --cpus-per-task=1

         module purge
         module use <path_to_modules>
         module load lfric

         export OMP_NUM_THREADS=1

         ulimit -s unlimited

         mpirun -n 6 ../bin/lfric_atm configuration.nml

      The resource settings in the Slurm header can be adjusted as required.
      To reproduce a suite run, inspect the corresponding ``job`` file in the
      suite log directory under ``cylc-run``. The resource requests used by
      the suite are recorded at the top of that file.

      Useful Slurm commands:

      #. Submit a job: ``sbatch <slurm_file>``

      #. Monitor jobs: ``squeue -u <userid>``

      #. Cancel a job:  ``scancel <jobid>``

      .. note::

         Within the Met Office environment (and potentially elsewhere),
         local workstation file systems may not be visible from the larger
         systems such as Spice.

         For the fastest build times, it is often best to build locally.
         However, if the resulting executable needs to be run on Spice,
         copy both the executable and configuration files to a shared
         location (for example, a data directory) before submitting the
         job.

      After the job completes:

      * Application output is written to the directory from which the job
        was run.
      * PET log files contain application log messages.
      * Standard output and error are written to ``job.out`` and
        ``job.err``.
      * Any XIOS messages are written to the corresponding XIOS ``.out``
        and ``.err`` files.

   .. tab-item:: PBS

      .. code-block:: shell

         #!/bin/bash
         #PBS -S /bin/bash
         #PBS -N lfric
         #PBS -o job.out
         #PBS -e job.err
         #PBS -q shared
         #PBS -l select=1:ncpus=6:mem=3gb
         #PBS -l walltime=5:00

         module use <path_to_modules>
         module switch PrgEnv-cray PrgEnv-cray/8.4.0
         module load cpe/23.05
         module switch cce cce/15.0.0
         module load lfric-cray/15.0.0/3.2

         export OMP_NUM_THREADS=1

         ulimit -s unlimited -c unlimited

         mpirun -n 6 ../bin/lfric_atm configuration.nml

      As with Slurm, adjust the PBS resource requests as needed. To
      reproduce a suite run, consult the corresponding ``job`` file under
      ``cylc-run``.

      The list of loaded modules may change over time. If the example above
      becomes out of date, use the suite-generated ``job`` file as the
      authoritative source.

      Useful PBS commands:

      #. Submit a job: ``qsub <pbs_file>``

      #. Monitor jobs: ``qstat -u <userid>``

      #. Cancel a job: ``qdel <jobid>``


Tips for Debugging
------------------

Once you can successfully build and run your application from the command line,
a number of techniques can make debugging LFRic code much easier.

Finding Generated Code
^^^^^^^^^^^^^^^^^^^^^^

Several parts of an LFRic application are generated automatically during the
build process. If a backtrace refers to line numbers in generated code, you can
find the corresponding source files in the ``working`` directory within your
application's top-level directory.

Shortening a Run
^^^^^^^^^^^^^^^^

When investigating an issue that occurs early in a simulation, reduce the
number of timesteps to speed up the test cycle.

Edit ``configuration.nml`` and modify the start and end timesteps in the
``&time`` namelist.

.. note::

   Entries in ``configuration.nml`` are often listed alphabetically, so
   ``timestep_end`` is likely to appear before ``timestep_start``. Ensure
   that the values are the right way around, or the run will fail.

Setting the Logging Level to "debug"
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This provides additional diagnostic output that can help identify the cause of
a problem. It also forces the logging system to flush its output buffer after
every message.

Without flushing, a crash can occur before important log messages are written
to disk, causing potentially valuable debugging information to be lost.
Although flushing the buffer after every message can reduce performance, this
overhead is usually insignificant during debugging runs.

To set the logging level to "debug", edit ``configuration.nml`` and set:

.. code-block:: fortran

   run_log_level='debug'

in the ``&logging`` namelist.

Enabling XIOS Debug Output
^^^^^^^^^^^^^^^^^^^^^^^^^^

To save disk space, many suites disable detailed XIOS output by default. As a
result, files such as ``xios_client_n.out`` and ``xios_client_n.err`` may not
be generated.

To enable these files, edit ``iodef.xml`` and set ``info_level`` and
``print_file`` as follows:

.. code-block:: xml

   <variable id="info_level" type="int">100</variable>
   <variable id="print_file" type="bool">.true.</variable>

This enables additional XIOS diagnostic output that can be useful when
investigating I/O issues.

Adding Logging Statements
^^^^^^^^^^^^^^^^^^^^^^^^^

If a variable is not currently included in the output, you can add temporary
logging statements to inspect its value.

First, ensure that the required logging symbols are available:

.. code-block:: fortran

   use log_mod, only : log_event, &
                       log_scratch_space, &
                       log_level_debug

You can then write variable values to the log:

.. code-block:: fortran

   write(log_scratch_space, "('My variable = ',i0)") my_variable
   call log_event(log_scratch_space, log_level_debug)

The message will be written to the PET log file for every processor that
executes the code.

When debugging numerical issues, it can be useful to compare variables at the
bit level rather than using their decimal representation.

For example, to display a 64-bit real value in hexadecimal form:

.. code-block:: fortran

   write(log_scratch_space, "('My real variable = ',z16)") my_real_variable
   call log_event(log_scratch_space, log_level_debug)

This can help identify subtle numerical differences between runs.

Editing preprocessed and generated files
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The build system processes and generates source code using preprocessors such as
the PSyclone code generator. All modified and unmodified code is put into the
``working`` directory before the final compilation stage. If files are edited
and the build is rerun, then the build will process and recompile modified files
and files that depend on those modified files. Commonly, such a rebuild is much
quicker than the original build as only a few files need to be recompiled.

The original files can be modified in the working copy, or the generated files
can be modified from within the working directory. Pros and cons are as follows:

* If original files are modified, it is easy to scrap the working directory and
  start afresh without losing changes. Then again, to back out changes, it may
  be necessary to check out the code again.
* The working directory holds generated files such as the PSyclone-generated PSy
  layer files. Modifying these files can be very helpful when debugging
  problems. And changes to a generated file can quickly be discarded by
  rebuilding after touching the file that was used to generate it.

Note that if an original ``.x90`` file is modified, both PSyclone-generated
files (a ``.f90`` file and a ``_psy.f90`` file, both with the same prefix as the
``.x90`` file) in the working directory will be overwritten. Bear this in mind
if you have made any extensive changes to one of those files in the working
directory: it is worth occasionally copying your changes to a safe location to
avoid accidentally over-writing them.

The ability to edit PSyclone-generated code has been useful, in particular, when
debugging numerical errors that cause infeasible numbers in fields or that cause
unexpected divergences between two runs, as code can be added to the PSy layer
subroutines to query the contents of fields.

There are some things that do not work:

* Adding or removing files, or adding new use statements often cannot be done
  safely as doing so can upset the dependency analyser.
* The Configurator generates files for reading namelists which have a
  ``_config_mod.f90`` suffix. The above method does not work on these.

