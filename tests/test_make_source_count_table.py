from pathlib import Path
import shutil
import subprocess
import sys

from astropy.table import Table


SCRIPT = (Path(__file__).resolve().parents[1] / 'members' / 'specz' /
          'scripts' / 'make_source_count_table.py')


def test_membership_counts_by_source_and_quality(tmp_path):
    scripts = tmp_path / 'scripts'
    pyrostat = tmp_path / 'pyrostat'
    scripts.mkdir()
    pyrostat.mkdir()
    script = scripts / SCRIPT.name
    shutil.copy(SCRIPT, script)

    specz = Table(rows=[('JP', 'A/B', 1.1), ('KG', '2', 1.1), ('DS', '', 1.1)],
                  names=('Source', 'Q', 'Spec-z'))
    specz.write(tmp_path / '2026-11-12.MOO_1142+1527.speczs.all.fits')
    members = Table(
        rows=[('JP', 'A/B'), ('JG', '1.0'), ('KG', '1'),
              ('KLr', '2.0'), ('PN', '0'), ('DS', ''), ('SD', '1.00')],
        names=('Source', 'Q'),
    )
    members.write(pyrostat / 'MOO_1142+1527.speczs.all.members.fits')

    result = subprocess.run(
        [sys.executable, str(script)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
    )
    assert result.returncode == 0, result.stderr
    output = (tmp_path / 'latex_tables' / 'specz_counts.tex').read_text()
    assert result.stdout == output + '\n'
    assert r'\begin{tabular}{lcccccccc}' in output
    assert r'$N_{\mathrm{mem}}$ & $N_{\mathrm{mem,good}}$' in output
    rows = {
        cells[0]: cells
        for line in output.splitlines()
        if ' & ' in line and not line.startswith(' &')
        for cells in [[cell.strip() for cell in line.rstrip('\\').split('&')]]
    }
    assert {name: cells[-2:] for name, cells in rows.items()} == {
        'JWST': ['2', '1'],
        'Internal': ['3', '2'],
        'Survey': ['2', '1'],
        'Total': ['7', '4'],
    }
