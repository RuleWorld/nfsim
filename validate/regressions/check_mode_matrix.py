"""Cross-mode regression matrix for NFsim.

Exercises representative fixtures across secondary simulator modes
(-connect, -no-bscb, -cb, -nocslf, and RNF set/update) to catch cross-mode
crashes, sanitizer errors, and semantic drift before merge.
"""
import math
import pathlib
import subprocess
import sys
import tempfile

BINARY = str(pathlib.Path(sys.argv[1]).resolve())
FIXTURES = pathlib.Path(__file__).resolve().parent


def run_nfsim(args, cwd, timeout=60):
    proc = subprocess.run(
        [BINARY, *args],
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    return proc.returncode, proc.stdout + proc.stderr


def parse_gdat(path):
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    assert len(lines) >= 2 and lines[0].startswith('#'), path.read_text()[:500]
    header = lines[0].lstrip('# ').split()
    rows = []
    for ln in lines[1:]:
        vals = [float(x) for x in ln.split()]
        assert len(vals) == len(header), (header, ln)
        assert all(math.isfinite(v) for v in vals), (header, ln)
        rows.append(vals)
    return header, rows


def check_fixture_modes(folder, name, sim_time, osteps, modes, parity_modes=()):
    xml = str(FIXTURES / (name + '.xml'))
    results = {}
    for mode in modes:
        tag = '_'.join(m.lstrip('-') for m in mode) or 'default'
        out = folder / '{0}_{1}.gdat'.format(name, tag)
        rc, text = run_nfsim(
            ['-xml', xml, '-o', str(out), '-sim', str(sim_time),
             '-oSteps', str(osteps), '-seed', '1', *mode],
            cwd=folder,
        )
        assert rc == 0 and out.exists(), (name, mode, rc, text[-2000:])
        header, rows = parse_gdat(out)
        assert len(rows) == osteps + 1, (name, mode, len(rows))
        results[mode] = (header, rows, out.read_text())

    # Check exact seed-1 parity for modes that must preserve trajectories.
    if () in results:
        base_text = results[()][2]
        for mode in parity_modes:
            if mode in results:
                assert results[mode][2] == base_text, (
                    'Trajectory mismatch for {0} between default and {1}'.format(name, mode)
                )


def check_rnf_set_update(folder, name, param, new_val, modes):
    # Copy XML locally so the RNF file uses a relative name (no '#' in paths).
    xml_copy = folder / ('rnf_' + name + '.xml')
    xml_copy.write_text((FIXTURES / (name + '.xml')).read_text())
    for mode in modes:
        tag = '_'.join(m.lstrip('-') for m in mode) or 'default'
        out_name = 'rnf_{0}_{1}.gdat'.format(name, tag)
        rnf = folder / 'rnf_{0}_{1}.rnf'.format(name, tag)
        rnf.write_text(
            '-xml {0}\n-o {1}\nbegin\nsim 0.2 1\nset {2} {3}\nupdate\nsim 0.2 1\nend\n'
            .format(xml_copy.name, out_name, param, new_val)
        )
        rc, text = run_nfsim(['-rnf', rnf.name, '-seed', '1', *mode], cwd=folder)
        out = folder / out_name
        assert rc == 0 and out.exists(), (name, mode, rc, text[-2000:])
        _, rows = parse_gdat(out)
        assert len(rows) >= 3 and rows[-1][0] > rows[0][0], (name, mode, len(rows))


with tempfile.TemporaryDirectory() as tmp:
    folder = pathlib.Path(tmp)

    # 1. Fixed species & deferred propensity updates (#167, #178)
    check_fixture_modes(
        folder, 'issue178', sim_time=1, osteps=2,
        modes=((), ('-connect',), ('-no-bscb',), ('-cb',), ('-nocslf',)),
        parity_modes=(('-connect',),),
    )
    check_fixture_modes(
        folder, 'issue167_fixed', sim_time=1, osteps=2,
        modes=((), ('-connect',), ('-no-bscb',), ('-cb',)),
    )

    # 2. Local functions: species-scope, head-tag, mixed-scope, DOR2 (FunctionProduct), synthesis (#173, #175, #176)
    for lf_fixture in ('issue173', 'issue173_head', 'issue173_mixed', 'issue173_pair', 'issue175', 'issue176'):
        check_fixture_modes(
            folder, lf_fixture, sim_time=0.5, osteps=2,
            modes=((), ('-connect',), ('-cb',), ('-no-bscb',)),
        )

    # 3. RNF set/update refresh for both molecule-scope (#176) and species-scope (#173) local functions
    check_rnf_set_update(folder, 'issue176', 'k', '0.5', modes=((), ('-connect',), ('-cb',)))
    check_rnf_set_update(folder, 'issue173', 'kCat', '2.0', modes=((), ('-connect',), ('-cb',)))

    # 4. Repeated sites, tags, context, and pure-context homodimers (#156, #164, #165)
    for sym_fixture in ('issue164', 'issue164_context', 'issue165', 'issue156'):
        check_fixture_modes(
            folder, sym_fixture, sim_time=0.5, osteps=2,
            modes=((), ('-connect',), ('-cb',), ('-nocslf',)),
        )

    # 5. Compartments & bimolecular function rate laws (#106, #168)
    for comp_fixture in ('issue106', 'issue168'):
        check_fixture_modes(
            folder, comp_fixture, sim_time=0.3, osteps=2,
            modes=((), ('-connect',), ('-no-bscb',), ('-cb',), ('-nocslf',)),
        )

    # 6. Arrhenius / EnergyPattern rules (#102)
    check_fixture_modes(
        folder, 'issue102', sim_time=0.5, osteps=2,
        modes=((), ('-connect',), ('-no-bscb',), ('-cb',)),
    )

print('Cross-mode matrix passed: default, -connect, -no-bscb, -cb, -nocslf, and RNF set/update.')
