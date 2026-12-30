"""
Check that Orchestra can find and start its two child servers.

Read-only: downloads nothing and changes nothing. Run from the Orchestra folder:

    python verify_setup.py

Exit code 0 if the required items are present, 1 otherwise. Missing optional items
(TCGA tumour networks, DepMap file) are reported as warnings, not failures.
"""

import os
import subprocess
import sys

try:
    import mcp_client
except ImportError as exc:  # Orchestra's own packages are not installed yet
    print(f"[FAIL] Orchestra's own packages are missing ({exc}).")
    print("       -> Activate Orchestra's virtual environment and run: pip install -r requirements.txt")
    sys.exit(1)

TCGA_CODES = ["blca", "brca", "cesc", "coad", "hnsc", "kirc", "lihc",
              "luad", "lusc", "ov", "paad", "prad", "stad", "ucec"]

problems = 0


def report(ok: bool, label: str, hint: str = "", required: bool = True) -> None:
    global problems
    mark = "OK  " if ok else ("FAIL" if required else "WARN")
    print(f"[{mark}] {label}")
    if not ok:
        if hint:
            print(f"       -> {hint}")
        if required:
            problems += 1


def check_server(name: str, directory: str, script: str, env_var: str, data_checks: list) -> None:
    print(f"\n{name}  ({directory})")
    found = os.path.isdir(directory)
    report(found, "folder found",
           f"Put a {name} folder next to Orchestra, or set {env_var} to its server script or folder.")
    if not found:
        return
    report(os.path.isfile(os.path.join(directory, script)), f"server script {script}",
           f"Is this a full {name} checkout?")
    python = mcp_client._venv_python(directory)
    own = os.path.abspath(python) == os.path.abspath(sys.executable)
    report(not own, "child virtual environment found",
           f"Create env/, venv/ or .venv/ inside {name} and install its requirements. "
           "Orchestra will otherwise use its own Python, which may lack the child's packages.",
           required=False)
    try:
        out = subprocess.run([python, "-c", "import mcp, numpy; print('ok')"], cwd=directory,
                             capture_output=True, text=True, timeout=60)
        report(out.returncode == 0, f"Python can import mcp and numpy ({python})",
               (out.stderr.strip().splitlines() or ["install the child's requirements"])[-1])
    except (OSError, subprocess.TimeoutExpired) as exc:
        report(False, "Python starts", str(exc))
    for label, rel, hint, required in data_checks:
        report(os.path.exists(os.path.join(directory, rel)), label, hint, required)


def main() -> int:
    print(f"Orchestra folder: {mcp_client._ORCHESTRA_DIR}")
    cascade = mcp_client._server_dir("CASCADE_SERVER_PATH", "CASCADE")
    regnet = mcp_client._server_dir("REGNETAGENTS_SERVER_PATH", "RegNetAgents")

    check_server(
        "CASCADE", cascade, "cascade_langgraph_mcp_server.py", "CASCADE_SERVER_PATH",
        [("GREmLN checkpoint models/model.ckpt", os.path.join("models", "model.ckpt"),
          "In the CASCADE folder run: pip install gdown && python scripts/download_model.py (about 120 MB).", True),
         ("population-average baseline networks", os.path.join("data", "networks", "epithelial_cell"),
          "Download the GREmLN networks (see CASCADE docs/DATA_SOURCES.md).", True)])
    check_server(
        "RegNetAgents", regnet, "regnetagents_langgraph_mcp_server.py", "REGNETAGENTS_SERVER_PATH",
        [("population-average baseline networks", os.path.join("models", "networks", "epithelial_cell"),
          "See RegNetAgents INSTALL.md.", True)])

    print("\nOptional: TCGA tumour networks (CC BY-NC-ND 4.0, non-commercial; installed separately)")
    for name, directory, rel in [
            ("CASCADE", cascade, os.path.join("data", "networks", "tcga")),
            ("RegNetAgents", regnet, os.path.join("models", "networks", "tcga"))]:
        base = os.path.join(directory, rel)
        have = [c for c in TCGA_CODES if os.path.isdir(os.path.join(base, c))]
        report(len(have) == len(TCGA_CODES), f"{name}: {len(have)} of {len(TCGA_CODES)} networks",
               "Run the TCGA setup step in that repo's README. Without it, tcga_network options fail; "
               "everything else works.", required=False)

    print("\nOptional: DepMap CRISPR essentiality (about 413 MB, downloaded by hand)")
    report(os.path.exists(os.path.join(cascade, "data", "depmap", "CRISPRGeneEffect.csv")),
           "CASCADE: data/depmap/CRISPRGeneEffect.csv",
           "Download CRISPRGeneEffect.csv from depmap.org/portal/download (latest DepMap Public release) "
           "and put it in the CASCADE folder under data/depmap/. Without it, the DepMap evidence "
           "source is missing; everything else works.", required=False)

    print()
    if problems:
        print(f"{problems} required item(s) missing. Fix the FAIL lines above and re-run.")
        return 1
    print("Required items present. Next: pytest tests/   then   python run_validation.py apc")
    return 0


if __name__ == "__main__":
    sys.exit(main())
