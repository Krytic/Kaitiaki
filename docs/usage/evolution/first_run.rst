Your First Kaitiaki Run
=======================

The simplest example of Kaitiaki is to run the evolution of a :math:`1 M_\odot`, solar metallicity star. This can be done with the following snippet:

.. code-block::

	import kaitiaki

	STARS = kaitiaki.STARS.STARSController()
	STARS.blit()
	STARS.load_default_modin()
	STARS.run()

Let's examine these in more detail.

How STARS works
---------------

STARS requires fundamentally three customisable things:

1. A model input
2. A data file
3. Opacity tables.

modin
^^^^^

The model input -- often shortened to the :code:`modin` file -- is the state of the model upon start of simulation. Kaitiaki ships a sample model input -- for :math:`1~M_\odot,~Z=0.020` (if you want to do something more interesting than the sun, you need to inflate it yourself -- see a future tutorial). The :code:`STARS.load_default_modin()` creates that file on disk for you.

data
^^^^

The data file is a list of potential inputs. The STARS manual has a more detailed list of parameters, but the default ones are set up to allow you to just immediately evolve a :math:`1~M_\odot` model until roughly the AGB phase. This is loaded in :code:`STARS.blit()`.

COtables
^^^^^^^^

The opacity tables are what enable you to run different metallicities. For instance, if you wanted to run a :math:`Z=0.014` model, you would need to load the z014 COtable. This is loaded in :code:`STARS.blit()`.

Read the evolution history
--------------------------

After STARS finishes, open the ``plot`` file in the run directory. Each
row describes a saved model. To try this example from the root of a
Kaitiaki checkout without running STARS, replace ``"plot"`` with
``"backup_data/pseudo_evolution/plot"``.

.. code-block:: python

    import kaitiaki

    history = kaitiaki.file.load("plot")
    print(len(history), "saved models")
    print(history.last()[["timestep", "age", "log(T)", "log(L)"]])

    ages = history.get("age")
    print("Time between the first and last models", ages[-1] - ages[0])

Use ``history.access().columns`` to see the available quantities.
``history.last()`` keeps the column labels in a one-row pandas DataFrame.
For a NumPy array of values from a single row, use ``history.state(0)``
for the first model or ``history.state(-1)`` for the last. Row positions
start at zero even when the first recorded ``timestep`` is much larger.

The loader recognises both ``plot`` and ``plot2`` by filename. If you
renamed the file, specify the reader directly, for example
``history = kaitiaki.file.plot("run1.plot")``.
