"""Builds the public code-and-results release (release_repo/) for https://github.com/guptam1989/Quantum-Readout-CPD.
Copies code, configs, PBS scripts, the analysis plan and every result file (JSON / Markdown / CSV / small NPZ tables), excludes raw data,
data caches, logs, credentials and unrelated files, and writes SHA256SUMS.   python scripts/make_release.py"""
import hashlib, os, re, shutil, glob

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DST = os.path.join(ROOT, "release_repo")
def _clear_readonly(func, path, _exc):
    """OneDrive can mark folders read-only on Windows: clear the attribute and retry the removal."""
    import stat
    os.chmod(path, stat.S_IWRITE)
    func(path)


if os.path.exists(DST):
    shutil.rmtree(DST, onerror=_clear_readonly)
os.makedirs(DST)
SKIP_DIRS = {"__pycache__", "data", "logs", "paper", "release_repo", "19-11-2026 Elsevier ESWA", ".git"}
SKIP_RES = ("_data", "a6_data", "a7_data")


def copy(rel):
    s, d = os.path.join(ROOT, rel), os.path.join(DST, rel)
    os.makedirs(os.path.dirname(d), exist_ok=True)
    shutil.copy2(s, d)


for f in sorted(os.listdir(ROOT)):
    if f.endswith(".py") or f in ("EXPERIMENT_PLAN.md", "download_data.sh"):
        copy(f)
for sub in ("src", "configs", "scripts"):
    for p in glob.glob(os.path.join(ROOT, sub, "**", "*"), recursive=True):
        rel = os.path.relpath(p, ROOT)
        if os.path.isfile(p) and "__pycache__" not in rel and not rel.endswith(".pyc"):
            copy(rel)
for p in glob.glob(os.path.join(ROOT, "results", "**", "*"), recursive=True):
    rel = os.path.relpath(p, ROOT)
    top = rel.split(os.sep)[1] if len(rel.split(os.sep)) > 1 else ""
    if not os.path.isfile(p) or top.endswith(SKIP_RES) or "_bits.npz" in rel and os.path.getsize(p) > 50e6:
        continue
    if p.endswith((".json", ".md", ".csv", ".txt", ".npz", ".png", ".pdf", ".flag", ".log")):
        copy(rel)
for pdir in ("paper_eswa", "paper_q"):
    for p in glob.glob(os.path.join(ROOT, pdir, "**", "*"), recursive=True):
        if os.path.isfile(p):
            copy(os.path.relpath(p, ROOT))
open(os.path.join(DST, "requirements.txt"), "w").write(
    "# environment of every reported run (institute HPC, Python 3.12.7)\nnumpy==2.5.4\nscipy==1.18.1\nmatplotlib==3.11.2\nPyYAML==6.0.3\n"
    "qiskit==2.6.2\nqiskit-aer==0.18.4\nqiskit-ibm-runtime==0.52.1\ntorch==2.5.1  # CPU build, LSTM autoencoder baseline only\n")
shutil.copy2(os.path.join(ROOT, "scripts", "release_README.md"), os.path.join(DST, "README.md"))
shutil.copy2(os.path.join(ROOT, "scripts", "release_LICENSE.txt"), os.path.join(DST, "LICENSE"))
for bad in glob.glob(os.path.join(DST, "**", "*qiskit-ibm*"), recursive=True) + glob.glob(os.path.join(DST, "**", "*.env"), recursive=True):
    os.remove(bad)
# the PBS scripts name the project directory on the institute cluster; the release runs them from the directory qsub was called in
HPC_DIR = re.compile(r"(?m)^cd /\S+/qae_cpd_\d+[ \t\r]*$")
for p in glob.glob(os.path.join(DST, "scripts", "*.pbs")):
    t = open(p, encoding="utf-8", newline="").read()
    if HPC_DIR.search(t):
        open(p, "w", encoding="utf-8", newline="").write(HPC_DIR.sub('cd "${PBS_O_WORKDIR:-.}"  # submit from the repository root', t))
lines = []
for p in sorted(glob.glob(os.path.join(DST, "**", "*"), recursive=True)):
    if os.path.isfile(p) and not p.endswith("SHA256SUMS"):
        lines.append(f"{hashlib.sha256(open(p, 'rb').read()).hexdigest()}  {os.path.relpath(p, DST).replace(os.sep, '/')}")
open(os.path.join(DST, "SHA256SUMS"), "w").write("\n".join(lines) + "\n")
size = sum(os.path.getsize(p) for p in glob.glob(os.path.join(DST, "**", "*"), recursive=True) if os.path.isfile(p))
print(f"release_repo: {len(lines)} files, {size / 1e6:.1f} MB")
