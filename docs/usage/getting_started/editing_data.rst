Edit an Aotearoa STARS data file
================================

Use ``kaitiaki.file.data`` to read and change parameters in an Aotearoa
STARS ``data`` file. Make a copy of an existing data file, name the copy
``data.example``, and run the example in the directory containing it.
The STARS executable is not needed.

.. code-block:: python

   import kaitiaki

   filename = "data.example"
   print(kaitiaki.file.data(filename).get("NCH"))

   with kaitiaki.file.data(filename) as editable:
       editable.set("NCH", 7)

   print(kaitiaki.file.data(filename).get("NCH"))  # 7

``get()`` accepts a parameter name or a list of names. For a list, it
returns a dictionary keyed by the supplied names. Parameter lookup is
case-insensitive.

``set()`` is available only on the object returned by the ``with``
block. It changes the file in place. Reopen the file after leaving the
block to check the new value.
