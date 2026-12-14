# Publish geneset to PyPI

## First release

1. Sign in to PyPI and open **Account settings → Publishing → Add a new pending publisher**. Enter these values and save. [PyPI Publishing](https://pypi.org/manage/account/publishing/) · [Trusted Publishing documentation](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/)

   | Field | Value |
   | --- | --- |
   | PyPI project name | `geneset` |
   | Owner | `reedliu` |
   | Repository name | `python-geneset` |
   | Workflow name | `publish.yml` |
   | Environment name | `pypi` |

2. Open **Actions → Build and publish geneset → Run workflow** on `main`. A manual run builds and tests the source distribution and wheels and saves them as artifacts. [GitHub Actions](https://github.com/reedliu/python-geneset/actions/workflows/publish.yml)
3. After that run passes, create a GitHub release with tag `v0.3.0` on the verified commit. The tag must match the package version in `pyproject.toml`. Publishing the GitHub release builds the distributions again and uploads them using PyPI Trusted Publishing. [New GitHub release](https://github.com/reedliu/python-geneset/releases/new)
4. Verify the release from a clean Python environment.

   ```bash
   python -m pip install "geneset==0.3.0"
   python -c "from importlib.metadata import version; print(version('geneset'))"
   ```

The workflow builds wheels for CPython 3.10–3.14 on Linux x86-64, Intel and Apple Silicon Macs, and Windows x86-64. The source distribution includes the native reader and its dependencies. CPython 3.9 uses the source distribution and needs a C/C++ compiler.

For later releases, increment the version, verify the build, and publish a matching GitHub release. The publisher settings carry forward to the new version.

If a release run builds all distributions and fails during upload, run **Build and publish geneset** on `main` with that run's numeric ID in `retry_run`. The workflow checks the release and its build artifacts before retrying.
