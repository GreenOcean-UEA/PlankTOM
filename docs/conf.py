# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

# Make the `inference` package importable for autodoc.
sys.path.insert(0, os.path.abspath('../inference'))

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'PlankTOM'
copyright = '2025, PlankTOM Contributors'
author = 'PlankTOM Contributors'
release = '12.2'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.viewcode',
    'sphinx.ext.githubpages',
    #'sphinx_fortran_domain', # an alternate effort that we aren't use right now
    'sphinxfortran.fortran_domain',
    'sphinxfortran.fortran_autodoc',
    'myst_parser'
]

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'venv']

# Heavy/native dependencies of the `inference` package that aren't needed
# to build the docs; mocking them avoids having to install them just for autodoc.
autodoc_mock_imports = [
    'eophis',
    'xarray',
    'joblib',
    'netCDF4',
    'sklearn',
]

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']

# -- MyST configuration ------------------------------------------------------
myst_enable_extensions = [
    "colon_fence",
    "deflist",
]
# Only resolve Markdown links against these domains. Without this, an
# unresolvable link is passed to sphinxfortran, which crashes on newer Sphinx
# ("'BuildEnvironment' object has no attribute 'warn'") instead of warning.
myst_ref_domains = ["std", "py"]

fortran_src = ['../src/']

## sphinx_fortran_domain setup that we don't use; basically
# an alternate effort to support Fortran autodoc.
# fortran_sources = ['../src/TOP/PlankTOM/']
# fortran_lexer = "regex"
# fortran_doc_chars = [">", "!"]
