Edit a STARS data file
======================

Use ``kaitiaki.file.data`` to read and change parameters in a Cambridge STARS
``data`` file. This example uses a copy of a fixture from the Kaitiaki checkout
and can be run from the checkout root after installing Kaitiaki. It does not
require the STARS executable.

.. code-block:: python

   from pathlib import Path
   from shutil import copyfile
   from tempfile import TemporaryDirectory

   import kaitiaki

   with TemporaryDirectory() as work_dir:
       data_path = Path(work_dir) / "data"
       copyfile("tests/fixtures/data.bak", data_path)

       data = kaitiaki.file.data(str(data_path))
       print(data.get("nm2"))  # 199 in the example file

       with kaitiaki.file.data(str(data_path)) as editable:
           editable.set("NCH", 7)

       updated = kaitiaki.file.data(str(data_path))
       print(updated.get("nch"))  # 7

``get`` accepts a single parameter name or a list of names. For a list, it
returns a dictionary keyed by the supplied names. Parameter lookup is
case-insensitive.

``set`` writes to the file you opened. Use a copy when experimenting with
parameters, and leave the ``with`` block before reopening the file to check
the result.
