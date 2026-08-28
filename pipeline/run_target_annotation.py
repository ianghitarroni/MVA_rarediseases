"""Run local SnpEff consequence annotation without shell redirection."""

from __future__ import annotations

import subprocess
import shlex
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "work" / "mva_snpeff.vcf"


def main() -> None:
    wsl_root = subprocess.check_output(
        ["wsl.exe", "wslpath", "-a", str(ROOT)], text=True
    ).strip()
    quoted_root = shlex.quote(wsl_root)
    quoted_data_dir = shlex.quote(f"{wsl_root}/resources/snpeff")
    command = [
        "wsl.exe",
        "bash",
        "-lc",
        f"cd {quoted_root} && "
        "java -Xmx4g -cp 'tools/portable/usr/share/java/*' org.snpeff.SnpEff ann "
        "-noStats -noLog -c tools/portable/etc/snpeff/snpEff.config "
        f"-dataDir {quoted_data_dir} "
        "mva_grch38_116 work/mva_norm.vcf.gz",
    ]
    with OUTPUT.open("wb") as target:
        completed = subprocess.run(command, cwd=ROOT, stdout=target, check=False)
    if completed.returncode:
        raise SystemExit(completed.returncode)
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
