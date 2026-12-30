.. ------------------------------------------------------------------------------
     (c) Crown copyright Met Office. All rights reserved.
     The file LICENCE, distributed with this code, contains details of the terms
     under which the code may be used.
   ------------------------------------------------------------------------------
.. _IO_performance_user_index:

I/O Performance
===============

Applications use XIOS (XML I/O Server) to manage the majority of data input and
all data output. XIOS is maintained at
`<https://gitlab.in2p3.fr/ipsl/projets/xios-projects/xios>`_ with published
`documentation <https://ipsl.pages.in2p3.fr/projets/xios-projects/xios/>`_.

``lfric_apps`` applications use XIOS in multiple I/O configurations which have
different performance characteristics:

* :ref:`Attached I/O <attached_io>`
* :ref:`Segregated Server I/O <segregated_server_io>`
* :ref:`Interleaved Server I/O <interleaved_server_io>`

Storage System
--------------

Performance characteristics of the storage system being used have large impacts
on I/O performance.  Implementation specific storage system interaction tuning
is a valuable optimisation surface.

It is recommended that storage system configuration is the first I/O optimisation
configuration that is addressed.

Lustre Striping
^^^^^^^^^^^^^^^

Lustre is a commonly used storage provision in high performance computing.

Lustre provides a key performance optimisation tool:
`Lustre Striping <https://wiki.lustre.org/index.php/Configuring_Lustre_File_Striping>`_
.

Well tuned Lustre stripe configuration that is complementary to the I/O characteristics
of the application shows excellent return in performance measurements.

Good striping is the essential first step for Lustre parallel I/O performance at
scale.  Striping should be analysed with respect to the performance configuration.

It is useful to consider striping compared to the scale and parallelism of the job
configuration.

* For a job running on a small number of nodes, with flash pools available, then

    *  a stripe configuration of ``4`` stripes of size ``4M`` may be suitable

        * ``lfs setstripe -c 4 -S 4m -p flash``


* For a job running on tens of nodes, with flash pools available, then

    *  a stripe configuration of ``32`` stripes of size ``4M`` may be suitable

        * ``lfs setstripe -c 32 -S 4m -p flash``

XIOS Control Parameters
-----------------------

XIOS provides control parametes which are useful for performance,
configured within the ``iodef.xml`` configuration.

A specific ``context`` is defined within an ``iodef.xml`` configuration file,
named ``xios``, for example.

.. code-block::xml

  <context id = "xios">
    <variable_definition>
      <variable_group id = "buffer">
        <variable id = "optimal_buffer_size" type = "string" >performance</variable>
        <variable id = "buffer_size_factor" type = "double" >1.0</variable>
        <variable id = "min_buffer_size" type = "int" >8192</variable>
      </variable_group>

      <variable_group id = "parameters" >
        <variable id = "transport_protocol" type="string" >p2p</variable>
        <variable id = "services_use_window_manager" type="bool">false</variable>
        ...
      </variable_group>
    </variable_definition>
  </context>


* variable ``optimal_buffer_size``

    * it is recommended to set this to ``performance``

* variable ``buffer_size_factor``

    * if simulations report significant ``Time spent waiting for free buffer``,
      then increasing this factor in significant increments
      (e.g. ``+= 0.3``, ``+=0.5``) can assist with performance, but require
      more memory for I/O server processes.

* variable ``min_buffer_size``

    * it is recommended to set this to the default ``8192``, or to leave this unspecified

* variable ``transport_protocol``

    * it is recommended to set this to ``p2p``

* variable ``services_use_window_manager``

    * it is recommended to set this to ``false``

.. _attached_io:

Attached I/O
------------

In ``Attached I/O`` mode, then the simulation or application ranks act as their own
I/O resource, using XIOS functionality to interact with the storage system.

This configuration works well for smaller workloads with a limited number of ranks,
perhaps running as a ``shared queue`` job.

In ``Attached I/O`` mode, then I/O operations are blocking, application code is limited
in how fast it can run and synchronise by the I/O block patterns.

This configuration often does not scale well with job size and complexity.

There is limited opportunity for I/O performance tuning.

Implementing Attached I/O
^^^^^^^^^^^^^^^^^^^^^^^^^

Launching applications in SPMD (Single Program Multiple Data) mode, with an
``mpiexec`` command (or similar) that only references the applications executable will
run any XIOS code in ``Attached I/O`` mode.

``lfric_apps`` provides site specific launch scripts, for example
`meto/launch-exe <https://github.com/MetOffice/lfric_apps/blob/main/rose-stem/site/meto/common/bin/launch-exe>`_
which configure the launch command based on the controlling environment variables.

Suites and tests may use this launch script and provide environment variables
to configure the ``mpiexec`` command.

Setting Environment variables for ``Attached I/O`` mode:

* ``XIOS_SERVER_MODE=False``

Server I/O
----------

In ``Server I/O`` mode, then the simulation or application ranks are run alongside
a set of I/O ranks, which are running ``xios_server.exe``, using ``MPI``  ``MPMD``
(Multiple programs, multiple data streams).

This configuration is significantly more scalable than ``Attached I/O`` mode.
It is commonly used for larger data volumes and for ``normal queue`` jobs running
on multiple HPC nodes.

These configurations are significantly more scalable than ``Attached I/O``.
In particular, application code is able to offload data to separate I/O processes,
allowing the application to continue activity with minimal impact from the storage
system's performance (as long as the I/O can continue fast enough to keep buffers
available to offload data).

.. _segregated_server_io:


Segregated Server I/O
---------------------

``Segregated Server I/O`` configurations place application ranks on separate nodes from I/O server ranks.
There are nodes which are dedicated to only running ``xios_server.exe`` processes.

Implementing Segregated Server I/O
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Launching applications in MPMD (Multiple Programs, Multiple Data streams) mode, with an
``mpiexec`` command (or similar) that references the applications executable and the
``xios_server.exe`` application will run the application in
``Segregated Server I/O`` mode.

``lfric_apps`` provides site specific launch scripts, for example
`meto/launch-exe <https://github.com/MetOffice/lfric_apps/blob/main/rose-stem/site/meto/common/bin/launch-exe>`_
which configure the launch command based on the controlling environment variables.

Suites and tests may use this launch script and provide environment variables
to configure the ``mpiexec`` command.

Setting Environment variables for ``Segregated Server I/O`` mode:

* ``XIOS_SERVER_MODE=True``

.. _interleaved_server_io:

Interleaved Server I/O
----------------------

``Interleaved Server I/O`` configurations place application and I/O server
ranks across nodes, with individual nodes hosting a mixture of application and
I/O processes.

Interleaving is a more complicated job layout on the high performance computer
because it commonly requires a specific configuration using the job scheduler for the
target HPC.

Interleaving can provide a further I/O performance benefit.  This is due to two
different performance limitations:

* MPI Network communication
    * Messages between application ranks and I/O ranks use the interconnect and
      networking implementation on the HPC.  Interleaving reduces the node-by-node
      messaging load, with fewer data offload messages being sent to each node in the
      configuration (compared to a small number of segregated  I/O nodes, which must
      receive all of the data offloads).

* Storage Throughput Parallelisation
    * Individual HPC nodes will have limits on how much each node may parallelise
      I/O.  Where more nodes are able to interact with the storage system directly, then
      more I/O throughput can be achieved.


Implementing Interleaved Server I/O
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``lfric_apps`` provides site specific launch scripts, for example
`meto/launch-exe <https://github.com/MetOffice/lfric_apps/blob/main/rose-stem/site/meto/common/bin/launch-exe>`_
which configure the launch command based on the controlling environment variables.

Suites and tests may use this launch script and provide environment variables
to configure the ``mpiexec`` command.

It is recommended to dedicate an entire NUMA region to I/O server executables
(though not every CPU must be a server) to preserve memory locality in the
model.

Suites
^^^^^^

For suites, the required environment variables for a given job can be found in
the :ref:`interleaving requirements <interleaving_requirements>` section of
the :ref:`executable interleaving <executable_interleaving_user_index>` page.

Rose-stem
^^^^^^^^^

For tasks wishing to use interleaving, see :ref:`these required settings <exec_interleaving_rose-stem>`.
As an example, the task definition might add this for an ``lfric_atm`` task:

.. code-block::text

    "interleaved": true,
    "mpi_parts": 2352,
    "threads": 2,
    "task_ranks_depth_pad": 2,
    "task_ranks_per_node": 168,
    "use_xios": true,
    "mpi_parts_xios": 168,
    "xios_ppn": 6,
    "xios_depth": 4,


Monitoring I/O Performance
--------------------------

I/O performance monitoring and analysis is an important factor in I/O
performance tuning.

Callipers
---------

``lfric_apps`` applications commonly include a range of timing callipers, which
are collected during a run and reported by the callipering implementation
(usually Vernier).

Analysing timers and comparing between runs is a primary tool in assessing and
managing I/O performance.

I/O performance can vary between runs, so detailed analysis techniques often
involve multiple runs for each experiment scenario configuration, and
statistically analysing results to differentiate between run-to-run variation
and statistically significant differences controlled by configuration
parameters.

Calliper Measurements
^^^^^^^^^^^^^^^^^^^^^

Specific named callipers which are useful measures of the I/O system's
performance (in ``Server I/O`` configurations) for a simulation run include:

* ``semi_implicit_timestep``

    * The time taken within time steps in the simulation
    * The aim is to have this measure unaffected by I/O in server mode.
      comparing this measure for runs with and without diagnostics can
      be useful.

* ``gungho_diagnostics_driver``

    * The time taken calculating and offloading diagnostics
    * 

* ``diags.*``

    * Targeted diagnostic group callipers.
    * These sum to part of the ``gungho_diagnostics_driver`` calliper.

* ``gungho_driver.timestep``

    * The total time taken for timesteps, including diagnostic processing
      and offloading.

* ``field.read``

    * The time spent receiving data from I/O server buffers from reads.
    * This is not a storage I/O calliper, as most of the actual data reading
      is done asynchronously by XIOS.

* field.write

    * The time spent writing data into client I/O buffers ready to offload.
    * This is not a storage I/O calliper, data is being offloaded to XIOS.

* xios.close_context_definition

    * The time spent within XIOS setting up the XIOS context once it is defined.
    * This is an MPI dominated process with significant impacts from data read
      from storage by XIOS.

* xios.context_finalise

    * The time spent completing the XIOS context's activities, including writing
      all data to the storage system.
    * In many configurations much of the data will already be written, but
      some time at the end of the run to complete data writing to storage
      is inevitable.



XIOS
----

XIOS logs provide further insights into the performance of the simulation I/O system.

XIOS provides log options, configured within the ``iodef.xml`` configuration.

A specific ``context`` is defined within an ``iodef.xml`` configuration file,
named ``xios``, for example.

.. code-block::xml

  <context id = "xios">
    <variable_definition>
      <variable_group id = "buffer">
        <variable id = "optimal_buffer_size" type = "string" >performance</variable>
        <variable id = "buffer_size_factor" type = "double" >1.0</variable>
        <variable id = "min_buffer_size" type = "int" >8192</variable>
      </variable_group>

      <variable_group id = "parameters" >
        <variable id = "transport_protocol" type="string" >p2p</variable>
        <variable id = "services_use_window_manager" type="bool">false</variable>
        <variable id = "using_server" type = "bool" >true</variable>
        <variable id = "info_level" type = "int" >1</variable>
        <variable id = "print_file" type="bool">true</variable>                                                                                                                
        <variable id = "reduce_logging" type="bool">true</variable>                                                                                                            
        <variable id = "log_type" type="string">log_profile</variable>
      </variable_group>
    </variable_definition>
  </context>

* The ``print_file`` variable, when ``true``, instructs ``XIOS`` to create log
  files specifically for its outputs.  If ``false`` then logs are sent to
  ``stdout`` and ``stderr``.
* The ``reduce_logging``, when ``true``, instructs ``XIOS`` to collate log file
  output into a small number of files.  If ``false`` then one ``.out`` and one
  ``.err`` file are created per process, which can lead to a large number of log
  files in a working directory, and is not performant for parallel file systems.
* The ``log_type`` variable enables more targeted log output to be generated by
  ``XIOS``, available types are:

    * ``log_protocol`` (provides log output for `transport_protocol` settings `one-sided` and `p2p`),
    * ``log_timers`` (includes additional event timers),
    * ``log_profile`` (includes additional timers for profiling)

See `<https://ipsl.pages.in2p3.fr/projets/xios-projects/xios/reference/reference/xios-parameters/>`_
for more details on XIOS configuration parameters.

XIOS Measurements
^^^^^^^^^^^^^^^^^

Some examples of key I/O performance measurements provided by XIOS:

* Client  ``Time spent waiting for free buffer``

    * This is time which is blocking, where the simulation is unable to offload data
      to I/O server processes in ``Server I/O`` configurations

* Server ``Processing events``

    * This is the total time spent with I/O processing events.  In ``Server I/O``
      configurations, then this time may be partially or mostly concurrent with
      simulation processing.


MPIIO
-----

The MPI I/O implementation sits between the parallel storage systems and the I/O
libraries.  Generally, for LFRic applications, then ``HDF5`` interfaces with ``MPIIO``,
which is called through the ``netCDF`` ``API`` by ``XIOS``.

``MPIIO`` offers additional monitoring, which is turned on using platform specific
controls, e.g. Cray ``MPICH`` provides environment variable switches:

.. code-block::text

    MPICH_MPIIO_STATS       = 1
    MPICH_MPIIO_TIMERS      = 1

As ``MPIIO`` is significantly influcenced by other ``MPI`` settings, then it can also be
useful to report the environment variables at run time, e.g. Cray ``MPICH`` provides
environment variable switches:

.. code-block::text

    MPICH_ENV_DISPLAY       = 1

Information from this logging profiles is commonly written to ``stderr``.

MPIIO reprting and statistics are provided per file object written, and include
information on factors such as imbalance, data send, waiting for collective, and
bandwidth.

The measure ``net write BW (MiB/s)`` is often a crucial measure.  Careful analysis
is useful, as this will depend on factors such as file size, numbers of writers,
striping configuration.

If files of similar size are seeing much worse net write rates later in a run
than earlier, then this can be an indicator that MPIIO is experiencing MPI problems.
