# PlankTOM Documentation

## Building the Documentation

The documentation using the Sphinx documentation generator, along with the `myst-parser` extension to support Markdown files.

### Install dependencies

We recommend setting up a virtual environment into which the dependencies for the
documentation generation system can be installed. You can do this using `venv`:

```bash
python -m venv venv
source venv/bin/activate  # On Windows use `venv\Scripts\activate`
pip install -r requirements.txt
```

### Build HTML documentation

```bash
make html
```

The built documentation will be in `_build/html/`. Open `_build/html/index.html` in a browser.

### Clean build files

```bash
make clean
```

## Documentation Structure

- `index.md` - Main documentation index
- `build.md` - Build instructions
- `testing/machines.md` - Machine-specific testing configurations
