=============
Configuration
=============

Settings of the numerical methods of TAT-C, such as the number of points of a
footprint. The defaults suit most analyses.

The settings of a process are those of :func:`tatc.config.get_rc`. Change one
before the analyses that it affects::

    from tatc import config

    config.get_rc().footprint_points_elliptical = 64

.. warning::

   A setting changed this way applies only to its process, and its value is not
   checked. The worker processes of a parallel trade study (``n_jobs``) take the
   defaults, unless the functions of the study change the setting themselves.
   The stores of studies do not record settings: use another namespace (see
   :class:`tatc.tradespace.ResultStore`) for results computed with others.

.. api-summary::

Runtime Configuration
---------------------

.. autopydantic_model:: tatc.config.RuntimeConfiguration
  :members:

Get and Load Settings
---------------------

.. autofunction:: tatc.config.get_rc

.. autofunction:: tatc.config.load_yaml_config

.. autoexception:: tatc.config.ConfigError
