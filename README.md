# yokota

A Python library and command-line project.

## Development setup

Requires Python 3.12 or later. From this directory in PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
.\.venv\Scripts\python.exe -m pytest
.\.venv\Scripts\python.exe -m yokota
.\.venv\Scripts\yokota.exe
```

Optional activation: `.\.venv\Scripts\Activate.ps1`. The commands above work without activation.

After the editable install, `from yokota import hello` works in scripts run with this virtual environment. Package code lives in `src/yokota/`, and tests live in `tests/`.

The `.venv` directory is local and ignored by Git. Recreate it with the setup commands on each machine.

## License

MIT; see LICENSE.
