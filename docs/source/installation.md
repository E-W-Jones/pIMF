# Installation
I will hopefully publish to [pypi](https://pypi.org) and [conda](https://docs.conda.io/en/latest/) once I have a setup.py file in version 1.0.

## From source
Download the source code, e.g. by cloning https://github.com/E-W-Jones/pIMF.

Run `pip install .` or `pip install '.[hdf5]'` if you want to save/read stochastically generated samples (note the quotes).

For everything needed to run tests, build documentation, etc. install the development version (note the quotes):

`pip install '.[dev]'`

## Requirements
For normal use, only `numpy` and `scipy` are required. If you want to save/read generated stochastic samples then `h5py` is also required. The `pyproject.toml` file includes a full list for development and testing.