
vdw 0.3
=======

Vdw is a python library for van der Waals fluid calculations, based on
the formulation of [Johnston (2014)](https://arxiv.org/abs/1402.1205).

The library is fairly rudimentary at present.  Install it from a clone of
this repository using `pip3 install .`, or `pip3 install '.[examples]'` to
also get matplotlib for the examples.
Read the docstrings for usage details.

For development, make an editable install from the project root with

~~~
$ python3 -m pip install -e . --user --config-settings editable_mode=compat
~~~

The `compat` editable mode installs a plain path entry pointing at the
source tree, which static analysis tools such as pyright and pylint can
follow.

Run the tests from the project root with

~~~
$ python3 -m unittest
~~~

Examples given in the `examples/` directory generate the following plots:

![van der Waals isotherms.](https://raw.githubusercontent.com/tomduck/vdw/refs/heads/main/images/pv-isotherms.svg)

![van der Waals isobars.](https://raw.githubusercontent.com/tomduck/vdw/refs/heads/main/images/Ts-isobars.svg)
