.. -----------------------------------------------------------------------------
     (c) Crown copyright Met Office. All rights reserved.
     The file LICENCE, distributed with this code, contains details of the terms
     under which the code may be used.
   -----------------------------------------------------------------------------
.. _launch_commands_and_schedulers:

Launch Commands and Job Schedulers
==================================

A scheduler will manage work being run on HPC platforms, including:

* targeting queues,
* requesting cores and nodes,
* requesting node types.

A launch command is responsible for defining the job layout, including facets such as:

* ``--ppn`` Processes/ Ranks per compute node.
* ``-n``  Number of processes to start
* ``--depth`` CPUs per process / rank. e.g. Run <application> with two CPUs per process.

(see ``man mpiexec`` for more information)

The layout must be consistent with the job definition, particularly:

* the number of nodes being requested
* the number of cores per node being compatible with:
    * the processes / ranks per compute node
    * the number of ``threads`` for ``OMP``
    * the CPUs per process / rank

.. _launcher_requirements:

Launcher requirements
---------------------

.. _launcher_env_vars:

Environment variables
---------------------

The standard launch method takes the following environment variables:


.. list-table::
   :widths: 8 8 8 25
   :header-rows: 1

   * - Key
     - Type
     - Default
     - Description
   * - **Required**
     -
     -
     -
   * - CORES_PER_NODE
     - Int
     - NA
     - The number of available CPU processors on the target hardware.
   * - EXEC_NAME
     - String
     - NA
     - The name of the executable to be run, for example ``lfric_atm``.
   * - RUN_METHOD
     - String
     - NA
     - The method by which to run the application. Validated against a list defined in ``launch-exe``.
   * - **Optional**
     -
     -
     -
   * - BIN_DIR
     - String
     - "."
     - The directory in which the executable (EXEC_NAME) is found. Defaults to directory that ``launch-exe`` was called from - not the ``launch-exe`` directory, necessarily.
   * - PAT_EXE_EXTEN
     - String
     - ""
     - An optional extension tacked on to the end of the EXEC_NAME variable's value. For example, "+pat" when using an executable instrumented with ``pat_build``.
   * - TOTAL_RANKS
     - Int
     - 1
     - The number of MPI ranks on which the application will be run.
   * - OMP_NUM_THREADS
     - Int
     - 1
     - The number of OpenMP threads the application will use.
   * - RANKS_DEPTH_PAD
     - String
     - 1
     - The number of CPUs between (and including) each MPI rank.
   * - CORES_PER_NODE_OVERRIDE
     - Int
     - 0
     - An override for the number of CPU processors on the target hardware. Used in PPN calculations for the main executable.
   * - EXTRA_LAUNCHER_OPTS
     - String
     - ""
     - Additional arguments that are placed directly before the executable. For example, ``perf`` counters. This is overridden if MEMORY_PROFILE is True.
   * - MEMORY_PROFILE
     - Boolean
     - False
     - Triggers recording of memory usage by the launched job. Overrides EXTRA_LAUNCHER_OPTS if True.
   * - NAMELIST_FILE
     - String
     - EXTRA_NAMELIST_FILES if set and not empty, else "configuration.nml"
     - The path to the namelist configuration file used by the application.
   * - INTERLEAVE_EXECS
     - Boolean
     - False
     - Activates the executable interleaving launcher. See :ref:`executable interleaving <executable_interleaving_user_index>` for more information.
   * - XIOS_SERVER_MODE
     - Boolean
     - False
     - Control whether XIOS server arguments are added to the launch command.
   * - XIOS_SERVER_RANKS
     - Int
     - mpi_parts_xios, otherwise 0 if XIOS_SERVER_MODE is False, 1 if XIOS_SERVER_MODE is True
     - The number of MPI ranks that will run the XIOS server executable.
   * - XIOS_NODES
     - Int
     - xios_nodes, otherwise 0 if XIOS_SERVER_MODE is False, 1 if XIOS_SERVER_MODE is True
     - The number of compute nodes that will run the XIOS server executable.
   * - XIOS_SERVER_EXEC_PATH
     - String
     - "xios_server.exe"
     - The path to the XIOS server executable.
   * - xios_nodes
     - Int
     - 0 if XIOS_SERVER_MODE is False, 1 if XIOS_SERVER_MODE is True
     - Controls the XIOS_NODES setting.
   * - mpi_parts_xios
     - Int
     - 0 if XIOS_SERVER_MODE is False, 1 if XIOS_SERVER_MODE is True
     - Controls the XIOS_SERVER_RANKS setting.


