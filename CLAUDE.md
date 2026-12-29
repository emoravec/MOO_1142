# MOO_1142

## Python environment

Always use the `MOO_1142` conda environment for everything Python in this repo: scripts, tests, notebooks, and one-off snippets.

Call its interpreter by full path, since shell commands do not activate the environment automatically:

```bash
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python path/to/script.py
/Users/emoravec/opt/anaconda3/envs/MOO_1142/bin/python -m pytest
```

- Do not use bare `python`/`python3`, the conda `base` environment, or the repo's `.venv` (a leftover without the project's packages).
- If a package is missing, say so and ask before installing it; do not switch environments to work around it.
- Environment specs and setup history are in `requirements/`.
