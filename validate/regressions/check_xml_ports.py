"""Focused XML regressions for RuleWorld/nfsim#102, #104, #105, #106, #107, #115, #116, #156, #159, #160, #162, #163, #164, #165, #167, #168, #170, #173, #175, #176, #177, #178 and #181."""
import pathlib
import math
import re
import struct
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

BINARY = str(pathlib.Path(sys.argv[1]).resolve())
FIXTURES = pathlib.Path(__file__).resolve().parent


def run(root, folder, name, extra=(), seed=123):
    xml = folder / (name + '.xml')
    ET.ElementTree(root).write(xml)
    output = folder / (name + '.gdat')
    proc = subprocess.run([BINARY, '-xml', str(xml), '-o', str(output),
                           '-sim', '2', '-oSteps', '4', '-seed', str(seed), *extra],
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    return proc, text, output.read_text() if output.exists() else ''


def final_mean(root, folder, name, column, seeds=200):
    values = []
    for seed in range(seeds):
        _, log, data = run(root, folder, '{0}_{1}'.format(name, seed),
                           seed=123 + seed)
        rows = [line.split() for line in data.splitlines()
                if line and not line.startswith('#')]
        header = next(line.lstrip('# ').split() for line in data.splitlines()
                      if line.startswith('#'))
        assert rows and column in header, (name, column, data, log)
        values.append(float(rows[-1][header.index(column)]))
    return sum(values) / len(values)


def load(name):
    root = ET.parse(FIXTURES / (name + '.xml')).getroot()
    for node in root.iter():
        node.tag = node.tag.split('}')[-1]
    return root


with tempfile.TemporaryDirectory() as temporary:
    folder = pathlib.Path(temporary)
    mixed = load('issue104')
    mixed_ab = final_mean(mixed, folder, 'mixed', 'MAB')
    # A local function that also reads a system observable outside its
    # argument must follow that observable. The published BNG reference for
    # this model at t=2 is AB ~= 29.8; freezing MAB at its initial value (the
    # old stale behaviour) gives ~26.4.
    assert 28.5 < mixed_ab < 31.0, mixed_ab

    local = load('issue104')
    # Keep the scoped term while removing the outside observable dependency.
    function = local.find('.//Function')
    expr = function.find('Expression')
    expr.text = 'k*(1+AC(x))'
    refs = function.find('ListOfReferences')
    for ref in list(refs):
        if ref.attrib.get('name') == 'MAB':
            refs.remove(ref)
    local_ab = final_mean(local, folder, 'local', 'MAB')
    assert local_ab > 24.0, local_ab
    # The stale value is exactly this no-global-term control, so the mixed
    # model must sit clearly above it.
    assert mixed_ab > local_ab + 2.0, (mixed_ab, local_ab)

    pattern = load('issue106')
    _, log, data = run(pattern, folder, 'pattern')
    assert data, log
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert list(map(float, rows[0][1:])) == [30, 20, 20, 10], rows[0]
    assert all(float(row[4]) == 10 for row in rows), rows
    molecules = load('issue106')
    for parent in molecules.iter():
        if parent.tag in ('Pattern', 'ReactantPattern', 'ProductPattern'):
            compartment = parent.attrib.pop('compartment', None)
            if compartment:
                for molecule in parent.findall('./ListOfMolecules/Molecule'):
                    molecule.attrib.setdefault('compartment', compartment)
    _, log, control = run(molecules, folder, 'molecules')
    assert data == control, (data, control, log)
    _, log, connected = run(pattern, folder, 'connected', ('-connect',))
    assert data == connected, (data, connected, log)

    override = load('issue106')
    observable = override.find(".//Observable[@name='AECp']/ListOfPatterns/Pattern")
    observable.find('./ListOfMolecules/Molecule').set('compartment', 'CP')
    _, log, data_override = run(override, folder, 'override')
    first = [line.split() for line in data_override.splitlines() if line and not line.startswith('#')][0]
    # Under BioNetGen's species-compartment semantics (#184), Pattern/@compartment="EC"
    # constrains the complex's species compartment while Molecule/@compartment="CP"
    # constrains the molecule's compartment, so A@CP (species compartment CP) matches 0.
    assert float(first[3]) == 0, first

    sparse = load('issue107')
    _, log, off = run(sparse, folder, 'sparse_off')
    _, log, on = run(sparse, folder, 'sparse_on', ('-connect',))
    assert off and off == on, (off, on, log)

    for tag in ('Pattern', 'ReactantPattern', 'ProductPattern'):
        invalid = load('issue106')
        invalid.find('.//' + tag).set('compartment', 'missing')
        _, log, _ = run(invalid, folder, 'unknown_' + tag)
        assert "unknown compartment 'missing'" in log, log

    # --- Issue #184: Membrane-spanning complexes: species-level compartment prefixes,
    # species transport with orientation flip, and molecule transport topology checks ---
    # 1. Species-level compartment prefix (@PM:) matches membrane-spanning L@EC.R@PM
    prefix_xml = folder / 'issue184_prefix.xml'
    ET.ElementTree(load('issue184_prefix')).write(prefix_xml)
    lr_end_vals = []
    for seed in range(1, 26):
        out = folder / f'issue184_prefix_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(prefix_xml), '-sim', '20', '-oSteps', '20',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        # t = 0: SLRpm=200, MLpm=200, SLec=0, LR=200
        assert list(map(float, rows[0][1:])) == [200.0, 200.0, 0.0, 200.0], rows[0]
        # Conservation at every step: SLRpm == MLpm == LR and LR + SLec == 200
        for row in rows:
            slrpm, mlpm, slec, lr = map(float, row[1:])
            assert slrpm == mlpm == lr, row
            assert lr + slec == 200.0, row
        lr_end_vals.append(float(rows[-1][4]))
    lr_end_mean = sum(lr_end_vals) / len(lr_end_vals)
    # Exact expectation: 200 * exp(-0.2 * 20) = 3.663
    assert abs(lr_end_mean - 3.663) < 2.0, lr_end_mean

    # 1b. Membrane binding @EC:L(r) + @PM:R(l) <-> @PM:L(r!1).R(l!1)
    binding_xml = folder / 'issue184_binding.xml'
    ET.ElementTree(load('issue184_binding')).write(binding_xml)
    bind_lr_vals = []
    for seed in range(1, 26):
        out = folder / f'issue184_binding_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(binding_xml), '-sim', '20', '-oSteps', '20',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        bind_lr_vals.append(float(rows[-1][1]))
    bind_lr_mean = sum(bind_lr_vals) / len(bind_lr_vals)
    # BioNetGen network reference: ~72.9 (without fix it stuck at ~168)
    assert abs(bind_lr_mean - 72.9) < 5.0, bind_lr_mean

    # 2. Species transport (@PM:R() -> @EM:R() moves L@EC -> L@EN) and
    # molecule transport (Q()@PM -> Q()@EM rejected when bound to K@EC)
    transport_xml = folder / 'issue184_transport.xml'
    ET.ElementTree(load('issue184_transport')).write(transport_xml)
    len_vals = []
    for seed in range(1, 21):
        out = folder / f'issue184_transport_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(transport_xml), '-sim', '20', '-oSteps', '20',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for row in rows:
            l_en, r_em, k_ec, q_em = map(float, row[1:])
            assert l_en == r_em, row
            assert k_ec == 200.0, row
            assert q_em == 0.0, row
        len_vals.append(float(rows[-1][1]))
    len_mean = sum(len_vals) / len(len_vals)
    # Exact expectation: 200 * (1 - exp(-0.3 * 20)) = 199.50
    assert abs(len_mean - 199.5) < 2.0, len_mean
    print('XML regressions passed (#184): membrane-spanning species compartment prefixes and transport.')

    # Numeric Arrhenius rates, directionality, expression-valued energies,
    # and RT=1 energy units (RT remains an ordinary XML parameter).
    energy = load('issue102')

    def expanded_rates(model, name):
        xml = folder / (name + '.xml')
        ET.ElementTree(model).write(xml)
        proc = subprocess.run([BINARY, '-xml', str(xml), '-o', str(folder / (name + '.gdat')),
                               '-v', '-sim', '0.001',
                               '-oSteps', '1', '-seed', '1'],
                              capture_output=True, text=True, timeout=30)
        log = proc.stdout + proc.stderr
        assert proc.returncode == 0, log
        rates = {}
        for direction, rule, value in re.findall(
                r'Created (forward|reverse)(?: state-change)? rule: (\S+)\s+rate=([0-9.eE+-]+)', log):
            rates[rule] = float(value)
        return rates

    rates_25 = expanded_rates(energy, 'energy_rt25')
    expected = {
        'Reversible_fwd': math.exp(-0.25 * math.log(1000)),
        '_reverse_Reversible_rev': math.exp(0.75 * math.log(1000)),
        'Unbind_rev': math.exp(-0.75 * math.log(1000)),
        'Bind_fwd': 1e-5,
        'Flip_fwd': math.exp(-0.25 * math.log(1000) - math.log(1000)),
        '_reverse_Flip_fwd': math.exp(0.75 * math.log(1000) - math.log(1000)),
        'OneWayUp_fwd': math.exp(-0.25 * math.log(1000)),
        'OneWayDown_fwd': math.exp(0.25 * math.log(1000)),
        'IndependentBind_fwd': math.exp(-0.25 * math.log(1000)),
        'IndependentUnbind_rev': math.exp(0.25 * math.log(1000)),
    }
    assert rates_25.keys() == expected.keys(), rates_25
    for rule, rate in expected.items():
        assert math.isclose(rates_25[rule], rate, rel_tol=1e-5), (rule, rates_25[rule], rate)

    # RT and dG are both rescaled, so expression values and all rates remain
    # identical; no extra RT division is applied by NFsim.
    energy_rt1 = load('issue102')
    for parameter in energy_rt1.findall('.//ListOfParameters/Parameter'):
        if parameter.attrib.get('id') == 'RT':
            parameter.set('value', '1')
            parameter.set('expr', '1')
        elif parameter.attrib.get('id') == 'dG':
            parameter.set('value', str(math.log(1000)))
            parameter.set('expr', str(math.log(1000)))
    rates_1 = expanded_rates(energy_rt1, 'energy_rt1')
    assert rates_1.keys() == rates_25.keys(), (rates_1, rates_25)
    for rule in rates_25:
        assert math.isclose(rates_1[rule], rates_25[rule], rel_tol=1e-5), (
            rule, rates_1[rule], rates_25[rule])

    for expression, expected_error in (('missing_energy', 'cannot evaluate energy expression'),
                                       ('1/0', 'not finite')):
        invalid = load('issue102')
        invalid.find('.//EnergyPattern').set('expression', expression)
        path = folder / ('invalid_energy_' + expression.replace('/', '_') + '.xml')
        ET.ElementTree(invalid).write(path)
        proc = subprocess.run([BINARY, '-xml', str(path), '-o', str(folder / (path.stem + '.gdat')), '-v'],
                              capture_output=True, text=True, timeout=30)
        assert expected_error in proc.stdout + proc.stderr, proc.stdout + proc.stderr

    overflow = load('issue102')
    overflow.find(".//Parameter[@id='Ea0']").set('value', '-1000')
    overflow.find(".//Parameter[@id='Ea0']").set('expr', '-1000')
    overflow_path = folder / 'overflow_rate.xml'
    ET.ElementTree(overflow).write(overflow_path)
    proc = subprocess.run([BINARY, '-xml', str(overflow_path), '-o', str(folder / 'overflow_rate.gdat'), '-v'],
                          capture_output=True, text=True, timeout=30)
    assert 'not finite and non-negative' in proc.stdout + proc.stderr, proc.stdout + proc.stderr

    # Native NFsim parity cases for issue #109 and #110, generated by BNG2.
    inheritance = load('issue109')
    _, log, data = run(inheritance, folder, 'issue109')
    assert data, log
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert all(float(rows[-1][index]) > 0 for index in (1, 2, 3)), rows[-1]

    placement = load('issue110_seed_bind')
    _, log, data = run(placement, folder, 'issue110_seed_bind')
    assert data, log
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert [float(rows[0][index]) for index in (1, 2)] == [100, 0], rows[0]
    assert float(rows[-1][3]) > 0, rows[-1]
    assert all(float(row[4]) == 0 for row in rows), rows

    connected_move = load('issue110_move')
    _, log, data = run(connected_move, folder, 'issue110_move')
    assert data, log
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert float(rows[-1][1]) == 100 and float(rows[-1][2]) == 0, rows[-1]
    assert float(rows[-1][3]) > 0 and float(rows[-1][4]) > 0, rows[-1]

    # Issue #115. A firing takes its product molecules out of their observables
    # and puts them back; a rate law read in between is read at a state the
    # system is never in. With one X, kgap*(1+9*Xp/Xtot) was 0/0 there: a_tot
    # became NaN and the run ended silently at the first X firing (the last
    # change in 20 seeds came at t = 1 to 62 of 500). The second model deletes
    # a molecule in the same firing, which updates propensities by another path
    # than the observables. In the third, 1+9*(Xtot-Xp) is negative in between
    # and in no state the system reaches, which ended the run with a crash. In
    # the fourth, kd/Xp with TotalRate is infinite once Xp is counted again and
    # before X has left the rule's reactants; in the fifth the same rule has two
    # reactants, and the rate was read with one of them back in the rule and
    # the other not.
    def issue115_runs(name, seeds, extra=()):
        xml = folder / (name + '.xml')
        ET.ElementTree(load(name)).write(xml)
        for seed in seeds:
            output = folder / '{0}_{1}.gdat'.format(name, seed)
            proc = subprocess.run([BINARY, '-xml', str(xml), '-o', str(output), '-sim', '500',
                                   '-oSteps', '500', '-seed', str(seed), *extra],
                                  capture_output=True, text=True, timeout=120)
            assert proc.returncode == 0 and output.exists(), (name, seed, proc.stdout + proc.stderr)
            yield seed, [[float(field) for field in line.split()]
                         for line in output.read_text().splitlines()
                         if line and not line.startswith('#')]

    # With -connect the products are put back in their reactions by another
    # function, which reads the rates too.
    for name in ('issue115', 'issue115_delete', 'issue115_negative', 'issue115_total_rate',
                 'issue115_bimolecular'):
        for extra in ((), ('-connect',)):
            for seed, rows in issue115_runs(name, range(1, 11), extra):
                changes = [after[0] for before, after in zip(rows, rows[1:])
                           if before[1:] != after[1:]]
                assert changes and changes[-1] >= 400, (
                    name, extra, seed, changes[-1] if changes else None)

    # What is held during a firing is applied after it. Here a synthesis rate,
    # kmake*Xp/Xtot, changes only when Xp does, and nothing else recomputes it:
    # if the held update were dropped, the selector would keep a stale total and
    # X would sit in its P state three quarters of the time (measured, 0.75 to
    # 0.77 over three sets of 20 seeds), where kp = kd puts it there half the
    # time (0.46 to 0.51).
    rows = [row for _, run in issue115_runs('issue115_refresh', range(1, 21)) for row in run]
    in_p = sum(row[1] for row in rows) / len(rows)
    assert 0.38 < in_p < 0.62, in_p

    # A rate law negative in a state the model reaches is refused, and the
    # message shows the offending function. For a composite rate law
    # (kgap*boost()) that function is a CompositeFunction and the plain one is
    # null: printing the plain one crashed the process (exit 139) before the
    # refusal could be made.
    negative = load('negative_composite_rate')
    xml = folder / 'negative_composite_rate.xml'
    ET.ElementTree(negative).write(xml)
    proc = subprocess.run([BINARY, '-xml', str(xml), '-o', str(folder / 'negative_composite_rate.gdat'),
                           '-sim', '10', '-oSteps', '10', '-seed', '1'],
                          capture_output=True, text=True, timeout=60)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1, (proc.returncode, text[-2000:])
    assert 'negative propensity (here -8)' in text and "Composite Function: '_rateLaw1()'" in text, text[-2000:]
    assert 'Observable:  Xtot = 1' in text, text[-2000:]

    # A non-integer seed amount is rounded to the nearest whole number, halves
    # up, as BioNetGen's SSA rounds it, with a warning; NFsim used to truncate
    # (#160). The amounts are LT = 1806.6, 19.703, 0.5 and 2.5.
    proc, text, data = run(load('issue160'), folder, 'issue160')
    assert proc.returncode == 0, (proc.returncode, text[-2000:])
    first = [line.split() for line in data.splitlines() if line and not line.startswith('#')][0]
    assert [float(x) for x in first[1:]] == [1807, 20, 1, 3], (first, text[-2000:])
    for message in ('A() (LT = 1806.6) is not a whole number; rounded to 1807',
                    'B() (19.703) is not a whole number; rounded to 20',
                    'C() (0.5) is not a whole number; rounded to 1',
                    'D() (2.5) is not a whole number; rounded to 3'):
        assert message in text, (message, text[-2000:])

    # A {MatchOnce} pattern in a Molecules observable counts each complex it
    # matches once, per pattern, and the patterns' counts are summed (#163).
    # NFsim counted every match.
    def issue163_rows(text):
        header = next(line.lstrip('# ').split() for line in text.splitlines() if line.startswith('#'))
        return [dict(zip(header, map(float, line.split()))) for line in text.splitlines()
                if line.strip() and not line.startswith('#')]

    def issue163_sim(name, seed, sim, steps, extra=()):
        output = folder / '{0}_{1}{2}.gdat'.format(name, seed, ''.join(extra))
        proc = subprocess.run([BINARY, '-xml', str(FIXTURES / (name + '.xml')), '-o', str(output),
                               '-sim', str(sim), '-oSteps', str(steps), '-seed', str(seed), *extra],
                              capture_output=True, text=True, timeout=60)
        text = proc.stdout + proc.stderr
        assert proc.returncode == 0, (name, extra, proc.returncode, text[-2000:])
        return issue163_rows(output.read_text())

    # BioNetGen 2.9.5's network groups for issue163.bngl. Counting every match
    # gave Aonce = 150, Two = Mixed = 280 and Bq = 130. BioNetGen ignores the
    # quantifier of a Molecules pattern, so {MatchOnce}B()>1 counts each
    # complex with a B once.
    expected = {'Aonce': 90, 'Aall': 150, 'Aspec': 90, 'Two': 170, 'Mixed': 220, 'Bq': 80}
    for extra in ((), ('-connect',)):
        first = issue163_sim('issue163', 1, 1, 1, extra)[0]
        assert {key: first[key] for key in expected} == expected, (extra, first)
    # With -no-bscb, complex bookkeeping is on only if the model asks for it
    # before the seed molecules are made. With no Species observable and no
    # quantifier left, the {MatchOnce} patterns must ask; turning it on later
    # gave Aonce = 100 and then an abort.
    no_species = load('issue163')
    observables = no_species.find('.//ListOfObservables')
    for observable in list(observables):
        if observable.attrib.get('type') == 'Species' or observable.attrib.get('name') == 'Bq':
            observables.remove(observable)
    proc, text, data = run(no_species, folder, 'issue163_no_species', extra=('-no-bscb',))
    assert proc.returncode == 0 and data, (proc.returncode, text[-2000:])
    first = issue163_rows(data)[0]
    kept = {key: value for key, value in expected.items() if key not in ('Aspec', 'Bq')}
    assert {key: first.get(key) for key in kept} == kept and 'Bq' not in first, first
    # Rate laws read the counts: Z at kz*Aonce, Zc and Zr at kc*Aonce(x) for
    # each complex with a C, and Zm at km*Aonce(x) for each A, where the two As
    # of A.C.A make one reactant in BioNetGen as in NFsim. fr also reads
    # Zrt, by a negligible amount, so each Zr made has NFsim reevaluate fr on
    # every complex from its molecules; fc is reevaluated only on the complex
    # that fired. BioNetGen's ODE run gives Zt = 90, Zct = Zrt = 1000 and
    # Zmt = 900 at t = 100; counting every match gave about 155, 2000, 2000 and
    # 1400 over these seeds.
    finals = [issue163_sim('issue163', seed, 100, 1)[-1] for seed in range(1, 21)]
    means = {key: sum(row[key] for row in finals) / len(finals) for key in ('Zt', 'Zct', 'Zrt', 'Zmt')}
    assert (80 < means['Zt'] < 100 and 965 < means['Zct'] < 1035 and 965 < means['Zrt'] < 1035
            and 870 < means['Zmt'] < 930), means
    # The same for a {MatchOnce} pattern with a quantifier, read by a local
    # function: Bq(x) is 1 for each complex with a B. BioNetGen's ODE run gives
    # Zqt = 300 at t = 10; counting every match gave about 400.
    finals = [issue163_sim('issue163_quantifier', seed, 10, 1)[-1]['Zqt'] for seed in range(1, 21)]
    assert 270 < sum(finals) / len(finals) < 330, finals

    # The binary output's header names the observables in the order of the
    # data. It listed each molecule type's Molecules observables in turn, so
    # it left out the Species observables, named an observable over two
    # molecule types twice, and could name them in another order.
    binary = folder / 'issue163_binary.gdat'
    proc = subprocess.run([BINARY, '-xml', str(FIXTURES / 'issue163.xml'), '-o', str(binary),
                           '-sim', '1', '-oSteps', '1', '-seed', '1', '-b'], capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, (proc.returncode, (proc.stdout + proc.stderr)[-2000:])
    text_rows = issue163_sim('issue163', 1, 1, 1)
    names = pathlib.Path(str(binary) + '.head').read_text().splitlines()[0].split()[2:]
    assert names == list(text_rows[0])[1:], (names, list(text_rows[0]))
    values = struct.unpack('{0}d'.format(binary.stat().st_size // 8), binary.read_bytes())
    assert [list(values[:len(names) + 1]), list(values[len(names) + 1:])] == [list(row.values()) for row in text_rows], (values, text_rows)

    # As complexes form and break, each {MatchOnce} Molecules observable equals
    # a Species observable with the same patterns, at every output. With -notf
    # the counts are made afresh at each output instead of kept up at each
    # firing, and they are the same.
    for connect in ((), ('-connect',)):
        runs = {}
        for notf in ((), ('-notf',)):
            extra = connect + notf
            rows = runs[notf] = issue163_sim('issue163_dynamic', 1, 20, 40, extra)
            assert len(rows) == 41, (extra, len(rows))
            for row in rows:
                assert (row['Aonce'] == row['Aspec'] and row['Two'] == row['STwo']
                        and row['ABonce'] == row['ABspec'] and row['Mixed'] == row['Aspec'] + row['Bb']), (extra, row)
            assert len({row['Aonce'] for row in rows}) > 10 and rows[-1]['Aonce'] < rows[-1]['Aall'], (extra, rows[-1])
        assert runs[()] == runs[('-notf',)], connect

    # A population molecule's count changes with no change to its complex: P
    # is only consumed and Q only made. The per-complex counts must follow it;
    # with -notf the Species counts stayed at 100 and 10.
    runs = {}
    for notf in ((), ('-notf',)):
        rows = runs[notf] = issue163_sim('issue163_population_hpp', 2, 10, 5, notf)
        assert len(rows) == 6 and all(row['Pm'] == row['Po'] == row['Ps'] and row['Qm'] == row['Qo'] == row['Qs']
                                      for row in rows), (notf, rows)
        assert (rows[0]['Pm'], rows[0]['Qm']) == (100, 10) and rows[-1]['Pm'] < 60 and rows[-1]['Qm'] > 40, (notf, rows)
    assert runs[()] == runs[('-notf',)], runs

    # A molecule that moves to another compartment, or that is deleted and
    # reused in another, changes compartment with no change to its complex.
    # With -notf the {MatchOnce} counts stayed at their first values, as the
    # Species counts did before.
    runs = {}
    for notf in ((), ('-notf',)):
        rows = runs[notf] = issue163_sim('issue163_compartment', 3, 10, 5, notf)
        assert len(rows) == 6 and all(row['Aec'] == row['AecO'] == row['AecS'] and row['Acp'] == row['AcpO'] == row['AcpS']
                                      for row in rows), (notf, rows)
        assert rows[0]['Aec'] == 100 and rows[-1]['Aec'] < 60 and rows[-1]['Acp'] > 30, (notf, rows)
    assert runs[()] == runs[('-notf',)], runs

    # Such an observable is counted per complex, as a Species observable is, so
    # a molecule that a fixed species puts back, or that addConcentration adds,
    # is counted into both kinds (#167). A Species observable of a fixed
    # species counted the As that rules took out or made, but not the ones
    # the fixed amount put back or took out, so it drifted: here it rose from
    # 10 to 102.
    # With -notf a firing counts nothing, and the counts are made afresh at
    # each output, so the molecules are only marked to be counted. Taking
    # them out of the counts gave a negative count once more A were made in
    # an output interval than there were at its start.
    for notf in ((), ('-notf',)):
        rows = issue163_sim('issue163_fixed', 1, 2, 4, notf)
        assert len(rows) == 5 and all(row['Am'] == row['Ao'] == row['As'] == 10 for row in rows), (notf, rows)
    output = folder / 'issue163_fixed_rnf.gdat'
    script = folder / 'issue163_fixed.rnf'
    script.write_text('-xml {0}\n-o {1}\nbegin\nsim 1 1\naddConcentration D() 5\nsim 1 1\nend\n'.format(
        FIXTURES / 'issue163_fixed.xml', output))
    proc = subprocess.run([BINARY, '-rnf', str(script), '-seed', '1'], capture_output=True, text=True, timeout=60)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 0 and 'Added 5 copies of D()' in text, (proc.returncode, text[-2000:])
    rows = issue163_rows(output.read_text())
    assert [[row[key] for key in ('Dm', 'Do', 'Ds')] for row in rows] == [[5] * 3, [5] * 3, [10] * 3, [10] * 3], rows

    # Issues #164 and #165. With -v NFsim lists every reaction before and after
    # the run, with its propensity a and, for each reactant, the matches it
    # holds (and, where the rate is a local function, the sum of their rate
    # factors). Each list is checked against counts worked out from the model.
    def reaction_lists(name, seed, extra=()):
        output = folder / '{0}_{1}_{2}.gdat'.format(name, seed, len(extra))
        proc = subprocess.run([BINARY, '-xml', str(FIXTURES / (name + '.xml')), '-o', str(output),
                               '-v', '-sim', '0.3', '-oSteps', '1', '-seed', str(seed), *extra],
                              capture_output=True, text=True, timeout=60)
        text = proc.stdout + proc.stderr
        assert proc.returncode == 0 and output.exists(), (name, seed, extra, text[-2000:])
        lists = []
        for block in text.split('All System Reactions:')[1:]:
            reactions = {}
            for line in block.splitlines():
                head = re.match(r'(?:DOR2?RxnClass: )?(\S+)\s+\(\s*(?:id=\d+,\s*)?baseRate=[^,]+,'
                                r'\s+a=([^,]+),\s+fired=(\d+) times', line)
                reactant = re.match(r'\s+-(\(DOR\d?\) )?\|(\d+) mappings\|', line)
                factors = re.match(r'\s+\(rateFactorSum=([^)]+)\)', line)
                if head:
                    current = reactions[head.group(1)] = {
                        'a': float(head.group(2)), 'fired': int(head.group(3)), 'matches': [], 'factors': []}
                elif reactant:
                    current['matches'].append(int(reactant.group(2)))
                    current['factors'].append(None)
                elif factors:
                    current['factors'][-1] = float(factors.group(1))
            lists.append(reactions)
        assert len(lists) == 2, (name, seed, extra, text[-2000:])
        lines = output.read_text().splitlines()
        header = lines[0].lstrip('# ').split()
        final = dict(zip(header, map(float, lines[-1].split())))
        return lists[0], lists[1], final

    def expect(reactions, name, a, matches, factors=None):
        # factors: for each reactant whose rate is a local function, the sum of
        # its rate factors; None for the others
        reaction = reactions[name]
        factors = factors or [None] * len(matches)
        assert math.isclose(reaction['a'], a, rel_tol=1e-5, abs_tol=1e-9), (name, reaction, a)
        assert reaction['matches'] == matches, (name, reaction, matches)
        assert [f is None for f in reaction['factors']] == [f is None for f in factors], (
            name, reaction, factors)
        assert all(math.isclose(got, want, rel_tol=1e-5, abs_tol=1e-9)
                   for got, want in zip(reaction['factors'], factors) if want is not None), (
            name, reaction, factors)

    # In issue164 each pattern passes through one of the two b sites of a D
    # (or L3, M3, A4) and has a match for each molecule that can sit there.
    # Matching starts at the molecule the rule changes, not at the repeated
    # site, so the choice is deeper in the pattern; in R3 there are two
    # choices, which give four matches. R4 picks two B4's in t~0 out of three
    # (six matches; two where one B4 is in t~1), with symmetry factor 1/2. R7
    # reads A7 two bonds from the B7 it changes; its rate is zero until Q7
    # flips A7, and must then follow. R8 and R9 have a rate factor for each
    # reactant, with the choice in the first and in the second; in R10 the
    # choice is in the reactant the rate reads; R11 is R8 with A only tagged.
    # In R12 both b sites of D hold the same B, which is one match. In R13 the
    # rule changes one B and reads a tag on the other, which must be the B the
    # first leaves. Rules Del1-Del10 delete complexes of R1, R8, R9 and R10,
    # which must take all their matches with them. In issue165 a tag sits on a
    # molecule that both matches of a pattern share, and must not double them.
    # In issue164_context the molecule at the repeated site is one a deletion
    # leaves or a MoveConnected rule names but does not move, which the rule
    # does not change, so each rule has one match per complex. When U takes a
    # Bn away, the match N holds must take the other Bn, or N moves it (Bad).
    # With -nocslf a rate factor is not refreshed over the whole complex when a
    # molecule in it changes, only when its match is made again, as R7's is
    # when Q7 flips A7; every tag in issue164 is on a molecule, so its rates
    # hold there too.
    fired = {}
    for extra in ((), ('-connect',), ('-nocslf',)):
        for seed in range(1, 6):
            start, end, obs = reaction_lists('issue164', seed, extra)
            expect(start, 'R1', 100, [100])
            expect(start, 'R2', 100, [100], [100])
            expect(start, 'R3', 200, [200])
            expect(start, 'R4', 110, [30 * 6 + 20 * 2])
            expect(start, 'R5', 0.02 * 100 * 50, [100, 50])
            expect(start, 'R6', 100 * 0.02 * 50, [100, 50], [None, 0.02 * 50])
            expect(start, 'R7', 0, [100], [0])
            expect(start, 'Q7', 50, [50])
            expect(start, 'R8', 0.02 * 100 * 50, [100, 50], [0.02 * 100, 50])
            expect(start, 'R9', 50 * 0.02 * 100, [50, 100], [50, 0.02 * 100])
            expect(start, 'R10', 100, [100], [100])
            expect(start, 'R11', 0.02 * 100 * 50, [100, 50], [0.02 * 100, 50])
            expect(start, 'R12', 50, [50])
            expect(start, 'R13', 50, [100], [50])
            b1 = 2 * obs['A1off']
            expect(end, 'R1', b1, [b1])
            b2 = 100 - obs['B2on']
            expect(end, 'R2', b2, [b2], [b2])
            # A complex where R3 fired once has one match left, and none where
            # it fired twice.
            b3 = 100 + 2 * obs['B3full'] - obs['B3on']
            expect(end, 'R3', b3, [b3])
            b4 = 6 * obs['X4three'] + 2 * obs['X4two']
            expect(end, 'R4', b4 / 2, [b4])
            b5, e5 = 2 * (50 - obs['A5on']), 50 - obs['E5on']
            expect(end, 'R5', 0.02 * b5 * e5, [b5, e5])
            b6, e6 = 2 * (50 - obs['A6on']), 50 - obs['A6on']
            expect(end, 'R6', b6 * 0.02 * e6, [b6, e6], [None, 0.02 * e6])
            expect(end, 'R7', 2 * obs['B7ready'], [obs['B7p']], [2 * obs['B7ready']])
            expect(end, 'Q7', 50 - obs['A7on'], [50 - obs['A7on']])
            b8, e8 = 2 * obs['A8off'], 50 - obs['E8on']
            expect(end, 'R8', 0.02 * b8 * e8, [b8, e8], [0.02 * b8, e8])
            b9, e9 = 2 * obs['A9off'], 50 - obs['E9on']
            expect(end, 'R9', e9 * 0.02 * b9, [e9, b9], [e9, 0.02 * b9])
            b10 = 2 * obs['A10off']
            expect(end, 'R10', b10, [b10], [b10])
            b11, e11 = 100 - obs['B11on'], 50 - obs['E11on']
            expect(end, 'R11', 0.02 * b11 * e11, [b11, e11], [0.02 * b11, e11])
            expect(end, 'R12', 50 - obs['A12on'], [50 - obs['A12on']])
            expect(end, 'R13', obs['A13off'], [2 * obs['A13off']], [obs['A13off']])
            assert obs['B13wrong'] == 0 and obs['B13p'] == 50, obs
            for name in ['R{0}'.format(index) for index in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13)] + [
                    'Del1', 'Del8', 'Del9', 'Del10']:
                fired[name] = fired.get(name, 0) + end[name]['fired']

            if extra == ('-nocslf',):
                continue
            start, end, obs = reaction_lists('issue165', seed, extra)
            for index in (2, 3, 4):
                name = 'R{0}'.format(index)
                expect(start, name, 50, [50], [50])
                left = 50 - obs['A{0}on'.format(index)]
                expect(end, name, left, [left], [left])
                fired[name + '_165'] = fired.get(name + '_165', 0) + end[name]['fired']

            start, end, obs = reaction_lists('issue164_context', seed, extra)
            for name, left in (('X', obs['Dxm']), ('Deg', obs['Rm']), ('Deg2', obs['R2m']), ('M', obs['Cec'])):
                expect(start, name, 50, [50])
                expect(end, name, left, [left])
                fired[name + '_context'] = fired.get(name + '_context', 0) + end[name]['fired']
            # BioNetGen writes U as one rule per b site of An
            expect(start, 'U_sym1', 500, [50])
            expect(start, 'U_sym2', 500, [50])
            expect(start, 'N', 100, [100])
            expect(end, 'N', obs['Cnec'], [obs['Cnec']])
            assert obs['Bad'] == 0, obs
            for name in ('U_sym1', 'U_sym2', 'N'):
                fired[name + '_context'] = fired.get(name + '_context', 0) + end[name]['fired']
    assert all(fired.values()), fired

    # Setup counts the seed molecules into the observables one at a time, and
    # a rate law that reads one was computed at every partial count (#162).
    # g() = kb*(A - thr), with A = 100 and no rule that changes A, is +5 for
    # the whole run at thr = 50, but setup computed it at A = 1 (-4.9) and
    # quit. It is now computed once, from the counted state.
    def rows_of(text):
        return [[float(x) for x in line.split()] for line in text.splitlines()
                if line and not line.startswith('#')]

    def issue162(thr):
        root = load('issue162')
        for attribute in ('value', 'expr'):
            root.find(".//Parameter[@id='thr']").set(attribute, thr)
        xml = folder / 'issue162_{0}.xml'.format(thr)
        ET.ElementTree(root).write(xml)
        return xml

    def issue162_sim(xml, seed):
        output = folder / '{0}_{1}.gdat'.format(xml.stem, seed)
        proc = subprocess.run([BINARY, '-xml', str(xml), '-o', str(output), '-sim', '0.5',
                               '-oSteps', '1', '-seed', str(seed)],
                              capture_output=True, text=True, timeout=60)
        return proc, proc.stdout + proc.stderr, rows_of(output.read_text()) if output.exists() else []

    # Each B decays at rate 5, so B(0.5) has mean 1000*exp(-2.5) = 82.085; the
    # standard error of a 20-seed mean is about 1.9.
    xml = issue162('50')
    finals = []
    for seed in range(1, 21):
        proc, text, rows = issue162_sim(xml, seed)
        assert proc.returncode == 0 and len(rows) == 2, (seed, proc.returncode, text[-2000:])
        finals.append(rows[-1][2])
    assert 74.0 < sum(finals) / len(finals) < 90.0, finals

    # At thr = 100 the rate is 0 at the start, and was -9.9 at A = 1.
    proc, text, rows = issue162_sim(issue162('100'), 1)
    assert proc.returncode == 0 and [row[2] for row in rows] == [1000, 1000], (rows, text[-2000:])

    # At thr = 101 the rate is -0.1 at the state the model starts in, and that
    # is still refused, at A = 100.
    proc, text, rows = issue162_sim(issue162('101'), 1)
    assert proc.returncode == 1, (proc.returncode, text[-2000:])
    assert 'negative propensity (here -0.1)' in text and 'Observable:  A = 100' in text, text[-2000:]

    # resetConcentrations takes every molecule out of the observables one at a
    # time before setup counts the saved ones back. At thr = 1 the model starts
    # (+9.9), but the reset computed the rate at A = 0 (-0.1) and quit.
    for thr in ('1', '50'):
        xml = issue162(thr)
        output = folder / 'issue162_reset_{0}.gdat'.format(thr)
        script = folder / 'issue162_reset_{0}.rnf'.format(thr)
        script.write_text('-xml {0}\n-o {1}\nbegin\nsaveConcentrations\nsim 0.5 1\n'
                          'resetConcentrations\nsim 0.5 1\nend\n'.format(xml, output))
        proc = subprocess.run([BINARY, '-rnf', str(script), '-seed', '1'],
                              capture_output=True, text=True, timeout=60)
        text = proc.stdout + proc.stderr
        assert proc.returncode == 0 and 'Reset concentrations to saved state.' in text, (
            thr, proc.returncode, text[-2000:])
        # t = 0 and 0.5, then the restored state at 0.5, and t = 1.
        rows = rows_of(output.read_text())
        assert len(rows) == 4 and rows[2][1:] == [100, 1000] and rows[3][2] < 1000, (thr, rows)

    # A bimolecular rule in a compartment with a function for its rate law
    # failed to load: setting its volume factor computed the rate before the
    # functions were prepared (#168). The rate at the start is kf times the
    # reactant counts over the compartment's size, and at the end it follows
    # the counts left.
    def function_rates(text):
        lists = []
        for block in text.split('All System Reactions:')[1:]:
            lists.append({match.group(1): (float(match.group(2)), int(match.group(3))) for match in re.finditer(
                r'ReactionClass: (\S+)\s+\(\s*baseFunction=\S+,\s+a=([^,]+), fired=(\d+) times', block)})
        assert len(lists) == 2, text[-2000:]
        return lists
    fired = {}
    for extra in ((), ('-connect',)):
        for seed in range(1, 4):
            output = folder / 'issue168_{0}_{1}.gdat'.format(seed, len(extra))
            proc = subprocess.run([BINARY, '-xml', str(FIXTURES / 'issue168.xml'), '-o', str(output), '-v',
                                   '-sim', '0.3', '-oSteps', '1', '-seed', str(seed), *extra],
                                  capture_output=True, text=True, timeout=60)
            text = proc.stdout + proc.stderr
            assert proc.returncode == 0 and output.exists(), (proc.returncode, text[-2000:])
            start, end = function_rates(text)
            lines = output.read_text().splitlines()
            obs = dict(zip(lines[0].lstrip('# ').split(), map(float, lines[-1].split())))
            for name, size, bound in (('R1', 2, obs['AB']), ('R2', 2, obs['GH']), ('R3', 3, obs['EF'])):
                assert math.isclose(start[name][0], 1e-3 * 1000 * 1000 / size, rel_tol=1e-5), (name, start)
                assert math.isclose(end[name][0], 1e-3 * (1000 - bound) ** 2 / size, rel_tol=1e-5), (name, end, obs)
                assert end[name][1] == bound, (name, end, obs)
                fired[name] = fired.get(name, 0) + end[name][1]
    assert all(fired.values()), fired

    # NFsim exits 1 when an error stops the run, and 0 when it runs (#170).
    # Each of these stopped with a message and exited 0.
    model = str(FIXTURES / 'issue168.xml')
    output = folder / 'issue170.gdat'
    def exit_status(args):
        if output.exists():
            output.unlink()
        proc = subprocess.run([BINARY, *args, '-seed', '1'], cwd=temporary, capture_output=True, text=True, timeout=60)
        return proc.returncode, proc.stdout + proc.stderr
    # The scripts name files relative to the folder NFsim runs in, since an RNF
    # file reads # as the start of a comment.
    (folder / 'issue170.xml').write_text(pathlib.Path(model).read_text())
    scripts = {}
    for name, header in (('issue170', '-xml issue170.xml\n-o issue170.gdat\n'),
                         ('issue170_missing', '-xml missing.xml\n-o issue170.gdat\n'),
                         # A line that is not a flag, and a flag the command
                         # line gives too: the script stopped there, the model
                         # loaded, and no command ran
                         ('issue170_stray', '-xml issue170.xml\n-o issue170.gdat\nstray\n'),
                         ('issue170_twice', '-xml issue170.xml\n-o issue170.gdat\n-seed 2\n')):
        scripts[name] = folder / (name + '.rnf')
        scripts[name].write_text(header + 'begin\nsim 0.1 1\nend\n')
    for args, status, message in (
            (['-xml', model, '-o', str(output), '-sim', '0.2', '-oTimes', '0,0.1,0.2'], 0, None),
            (['-xml', model, '-o', str(output), '-sim', '0.2', '-oTimes', '0,0.1,0.1'], 1, 'must be strictly increasing'),
            (['-xml', model, '-o', str(output), '-sim', '0.2', '-oTimes', '0,0.1,5'], 1, 'exceeds -sim duration'),
            (['-xml', model, '-o', str(output), '-sim', '0.2', '-oTimes', '0,x,0.2'], 1, "as a number: 'x'"),
            (['-xml', str(folder / 'missing.xml'), '-o', str(output), '-sim', '0.2', '-oSteps', '2'], 1,
             'I could not find / open it'),
            (['-o', str(output), '-sim', '0.2'], 1, 'could not identify what you wanted to do'),
            (['-xml', model, '-o', str(output), '-sim', '0.2', '-oSteps', '2', '-profile',
              str(folder / 'missing' / 'profile.txt')], 1, 'could not write the profile'),
            (['-rnf', str(scripts['issue170'])], 0, None),
            (['-rnf', str(scripts['issue170_missing'])], 1, 'I could not find / open it'),
            (['-rnf', str(scripts['issue170_stray'])], 1, 'This line gives no argument'),
            (['-rnf', str(scripts['issue170_twice'])], 1, 'This argument was previously defined'),
            (['-rnf', str(folder / 'missing.rnf')], 1, 'Error when running the RNF script'),
            (['-help'], 0, None)):
        returncode, text = exit_status(args)
        assert returncode == status, (args, returncode, text[-2000:])
        assert message is None or message in text, (args, message, text[-2000:])
        if status == 1 and args[0] == '-rnf':
            assert not output.exists(), (args, output.read_text())
        if status == 0 and args[0] != '-help':
            rows = [line for line in output.read_text().splitlines() if line and not line.startswith('#')]
            assert len(rows) == (3 if '-oTimes' in args else 2), (args, rows)

    # A local function of species scope is read at the head, the molecule the
    # rule's matches are kept under (#173). Its value is kept on every molecule
    # of the head's type in the species, and when it changes, each of them is
    # updated in turn and re-evaluates the matches it heads, so only the head's
    # copy is sure to be current. When the tag was on a molecule the rule does
    # not change, the function was read there. If that molecule was of another
    # type, every evaluation threw an exception, which made the run slow, and
    # with a tag on each of two reactants nothing caught it and NFsim stopped;
    # otherwise the rate went stale. A function read with species scope must
    # also be marked to be kept current on its species, and when a rate law
    # also read a function with molecule scope, the one marked could be the
    # other one. Each rule's rate, before and after the run, is the one its
    # fixture's observables give.
    for name, start, expected in (
            ('issue173', {'_R1': 1500, '_R2': 1500},
             lambda row: {'_R1': row['Cu'] + row['CuR1'], '_R2': row['Rs0'] + row['Rs0m1']}),
            ('issue173_head', {'_R1': 1200, '_R2': 900},
             lambda row: {'_R1': row['Ry0'] + row['Ry0P1'] + row['Ry0m1'], '_R2': row['M'] + row['Mm1']}),
            ('issue173_pair', {'_R1': 22500},
             lambda row: {'_R1': (row['Bf'] + row['BfA1']) * (row['Df'] + row['DfC1'])}),
            ('issue173_mixed', {'_R1': 2250},
             lambda row: {'_R1': row['Cu'] + row['CuR1'] + row['Cuq1'] + row['CuR1q1']})):
        for extra in ((), ('-connect',)):
            for seed in range(1, 6):
                first, last, obs = reaction_lists(name, seed, extra)
                for reactions, values in ((first, start), (last, expected(obs))):
                    for rule, value in values.items():
                        assert math.isclose(reactions[rule]['a'], value, rel_tol=1e-9), \
                            (name, extra, seed, rule, reactions[rule], obs)

    def run_cli(args):
        proc = subprocess.run([BINARY, *args], cwd=temporary, capture_output=True, text=True, timeout=60)
        return proc.returncode, proc.stdout + proc.stderr

    def parse_gdat(path):
        lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
        header = lines[0].lstrip('#').split()
        return [dict(zip(header, (float(x) for x in line.split()))) for line in lines[1:]]

    # #178: -no-bscb must not abort with std::out_of_range when replenishing a fixed species.
    out_178 = folder / 'issue178.gdat'
    rc, text = run_cli(['-xml', str(FIXTURES / 'issue178.xml'), '-sim', '10', '-oSteps', '10',
                        '-seed', '1', '-no-bscb', '-o', str(out_178)])
    assert rc == 0, (rc, text[-2000:])
    rows_178 = parse_gdat(out_178)
    assert rows_178[-1]['Xfree'] == 50.0 and rows_178[-1]['Afree'] < 100.0, rows_178[-1]

    # #176: RNF set/update must refresh molecule-scope local functions on every molecule in a complex.
    d00_sum = d01_sum = d11_sum = 0.0
    for seed in range(1, 11):
        out_176 = folder / f'issue176_{seed}.gdat'
        rnf_176 = folder / f'issue176_{seed}.rnf'
        rnf_176.write_text(f'-xml {FIXTURES / "issue176.xml"}\n-o {out_176}\n-seed {seed}\n'
                           'begin\nsim 1 1\nset k 0.2\nupdate\nsim 1 1\nend\n')
        rc, text = run_cli(['-rnf', str(rnf_176)])
        assert rc == 0, (seed, rc, text[-2000:])
        last = parse_gdat(out_176)[-1]
        d00_sum += last['D00']
        d01_sum += last['D01']
        d11_sum += last['D11']
    assert abs(d00_sum / 10.0 - 1000.0 * math.exp(-0.3)) < 25.0, d00_sum / 10.0
    assert abs(d01_sum / 10.0 - 2000.0 * math.exp(-0.75)) < 35.0, d01_sum / 10.0
    assert abs(d11_sum / 10.0 - 1000.0 * math.exp(-1.2)) < 25.0, d11_sum / 10.0

    # #175: Newly synthesized species with no Type-II molecules of a species-scope local function
    # must still receive its initial species-scope rate (not 0).
    for extra in ((), ('-no-bscb',)):
        first, last, obs = reaction_lists('issue175', 1, extra)
        expected_r3 = obs['Ps0'] + obs['Ps0Ub']
        r3_key = next(k for k in last if k.endswith('R3'))
        assert math.isclose(last[r3_key]['a'], expected_r3, rel_tol=1e-9), (extra, last[r3_key], obs)

    # #167: Fixed-species replenishment inside the firing hold and addConcentration deferred hold.
    out_167f = folder / 'issue167_fixed.gdat'
    rc, text = run_cli(['-xml', str(FIXTURES / 'issue167_fixed.xml'), '-sim', '2', '-oSteps', '4',
                        '-seed', '1', '-o', str(out_167f)])
    assert rc == 0, (rc, text[-2000:])
    assert parse_gdat(out_167f)[-1]['Am'] == 1.0

    out_167a = folder / 'issue167_addconc.gdat'
    rnf_167a = folder / 'issue167_addconc.rnf'
    rnf_167a.write_text(f'-xml {FIXTURES / "issue167_addconc.xml"}\n-o {out_167a}\n-seed 1\n'
                        'begin\nsim 1 1\naddConcentration A(b) 5\nsim 1 1\nend\n')
    rc, text = run_cli(['-rnf', str(rnf_167a)])
    assert rc == 0, (rc, text[-2000:])
    last_167a = parse_gdat(out_167a)[-1]
    assert last_167a['Afree'] == 5.0 and last_167a['Atot'] == 5.0, last_167a

    # #159: Species file (-ss) includes @<compartment> for compartmental models.
    ss_159 = folder / 'issue159.species'
    out_159 = folder / 'issue159.gdat'
    rc, text = run_cli(['-xml', str(FIXTURES / 'issue159.xml'), '-sim', '5', '-oSteps', '5',
                        '-seed', '1', '-o', str(out_159), '-ss', str(ss_159)])
    assert rc == 0, (rc, text[-2000:])
    sp_lines = [l.strip() for l in ss_159.read_text().splitlines() if l.strip() and not l.startswith('#')]
    assert len(sp_lines) >= 2 and all(('@EC' in l.split()[0] or '@PM' in l.split()[0]) for l in sp_lines), sp_lines

    # #156: Pure-context homodimer/ring catalyst in DOR rules counted once per complex.
    first_156, _, _ = reaction_lists('issue156', 1, ())
    for rule in ('R_basic', 'R_dor_sub', 'R_dor_asym', 'R_dor_cat', 'R_dor_ring'):
        assert math.isclose(first_156[rule]['a'], 1.0, rel_tol=1e-9), (rule, first_156[rule])

    # #105: Parameters load before compartments so sizeParameter resolves and updates zero-order rules.
    out_105 = folder / 'issue105.gdat'
    rnf_105 = folder / 'issue105.rnf'
    rnf_105.write_text(f'-xml {FIXTURES / "issue105.xml"}\n-o {out_105}\n-seed 1\n'
                       'begin\nset Vc 4\nupdate\nsim 4 4\nend\n')
    rc, text = run_cli(['-rnf', str(rnf_105)])
    assert rc == 0, (rc, text[-2000:])
    assert parse_gdat(out_105)[-1]['Atot'] > 4500.0, parse_gdat(out_105)[-1]

    # #116 Part 1: Distant complex split refreshes per-complex rule propensity.
    first_116, last_116, obs_116 = reaction_lists('issue116_split', 1, ())
    assert math.isclose(first_116['act']['a'], 0.1, rel_tol=1e-9), first_116['act']
    assert obs_116['RC'] == 2.0 and math.isclose(last_116['act']['a'], 0.2, rel_tol=1e-9), (last_116['act'], obs_116)

    # #116 Part 4 & #177: an2.xml byte-identical with -connect and with -profile.
    an2_xml = FIXTURES.parent.parent / 'test' / 'AN_chemotaxis' / 'an2.xml'
    an2_full = folder / 'an2_full.gdat'
    an2_conn = folder / 'an2_conn.gdat'
    an2_prof_gdat = folder / 'an2_prof.gdat'
    an2_prof_tsv = folder / 'an2_prof.tsv'
    for args in (
            ['-xml', str(an2_xml), '-sim', '10', '-oSteps', '10', '-seed', '1', '-o', str(an2_full)],
            ['-xml', str(an2_xml), '-sim', '10', '-oSteps', '10', '-seed', '1', '-connect', '-o', str(an2_conn)],
            ['-xml', str(an2_xml), '-sim', '10', '-oSteps', '10', '-seed', '1', '-o', str(an2_prof_gdat), '-profile', str(an2_prof_tsv)]):
        rc, text = run_cli(args)
        assert rc == 0, (args, rc, text[-2000:])
    assert an2_full.read_text() == an2_conn.read_text(), '#116 part 4: an2 -connect differed'
    assert an2_full.read_text() == an2_prof_gdat.read_text(), '#177: an2 -profile differed'
    assert 'template_compare_calls' in an2_prof_tsv.read_text()

    # A negative or NaN elementary rate constant is refused at load (whether
    # given by a parameter or a literal) and when set negative after load (#181).
    neg_param = load('issue181')
    neg_param.find(".//Parameter[@id='k']").set('value', '-1')
    neg_param.find(".//Parameter[@id='k']").set('expr', '-1')
    proc, text, data = run(neg_param, folder, 'issue181_neg_param')
    assert proc.returncode == 1, (proc.returncode, text)
    assert 'negative or non-numeric rate constant' in text and 'R1' in text, text
    assert not data, data

    neg_literal = load('issue181')
    neg_literal.find(".//ReactionRule[@name='R1']//RateConstant").set('value', '-1')
    proc, text, data = run(neg_literal, folder, 'issue181_neg_literal')
    assert proc.returncode == 1, (proc.returncode, text)
    assert 'negative or non-numeric rate constant' in text and 'R1' in text, text
    assert not data, data

    nan_param = load('issue181')
    nan_param.find(".//Parameter[@id='k']").set('value', 'NaN')
    nan_param.find(".//Parameter[@id='k']").set('expr', 'NaN')
    proc, text, data = run(nan_param, folder, 'issue181_nan_param')
    assert proc.returncode == 1, (proc.returncode, text)
    assert not data, data

    # Negative at load via RNF script that later raises k must still be refused at load.
    neg_rnf_xml = folder / 'issue181_neg_rnf.xml'
    ET.ElementTree(neg_param).write(neg_rnf_xml)
    neg_rnf_out = folder / 'issue181_neg_rnf.gdat'
    neg_rnf = folder / 'issue181_neg_rnf.rnf'
    neg_rnf.write_text(
        '-xml issue181_neg_rnf.xml\n'
        '-o issue181_neg_rnf.gdat\n'
        '-seed 1\n'
        'begin\n'
        'sim 1 1\n'
        'set k 5\n'
        'update\n'
        'sim 1 1\n'
        'end\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(neg_rnf)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1, (proc.returncode, text)
    assert 'negative or non-numeric rate constant' in text and 'R1' in text, text
    assert not neg_rnf_out.exists(), neg_rnf_out.read_text()

    # Positive at load, then set negative in an RNF script: refused on update.
    pos_rnf_xml = folder / 'issue181_pos_rnf.xml'
    ET.ElementTree(load('issue181')).write(pos_rnf_xml)
    pos_rnf = folder / 'issue181_pos_rnf.rnf'
    pos_rnf.write_text(
        '-xml issue181_pos_rnf.xml\n'
        '-o issue181_pos_rnf.gdat\n'
        '-seed 1\n'
        'begin\n'
        'set k -1\n'
        'update\n'
        'sim 1 1\n'
        'end\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(pos_rnf)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1, (proc.returncode, text)
    assert 'cannot be negative' in text and 'R1' in text and "'k'" in text, text

    # Zero at load, then set negative in an RNF script: refused on update.
    zero_model = load('issue181')
    zero_model.find(".//Parameter[@id='k']").set('value', '0')
    zero_model.find(".//Parameter[@id='k']").set('expr', '0')
    zero_rnf_xml = folder / 'issue181_zero_rnf.xml'
    ET.ElementTree(zero_model).write(zero_rnf_xml)
    zero_to_neg = folder / 'issue181_zero_to_neg.rnf'
    zero_to_neg.write_text(
        '-xml issue181_zero_rnf.xml\n'
        '-o issue181_zero_to_neg.gdat\n'
        '-seed 1\n'
        'begin\n'
        'set k -1\n'
        'update\n'
        'sim 1 1\n'
        'end\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(zero_to_neg)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1, (proc.returncode, text)
    assert 'cannot be negative' in text and 'R1' in text and "'k'" in text, text

    # Control: zero at load raised to 5 still works, and positive lowered to 0 still works.
    zero_to_pos_out = folder / 'issue181_zero_to_pos.gdat'
    zero_to_pos = folder / 'issue181_zero_to_pos.rnf'
    zero_to_pos.write_text(
        '-xml issue181_zero_rnf.xml\n'
        '-o issue181_zero_to_pos.gdat\n'
        '-seed 1\n'
        'begin\n'
        'sim 1 1\n'
        'set k 5\n'
        'update\n'
        'sim 1 1\n'
        'end\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(zero_to_pos)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 0 and zero_to_pos_out.exists(), (proc.returncode, text)
    rows = [line.split() for line in zero_to_pos_out.read_text().splitlines()
            if line and not line.startswith('#')]
    assert float(rows[1][1]) == 0.0 and float(rows[-1][1]) > 90.0, rows

    pos_to_zero_out = folder / 'issue181_pos_to_zero.gdat'
    pos_to_zero = folder / 'issue181_pos_to_zero.rnf'
    pos_to_zero.write_text(
        '-xml issue181_pos_rnf.xml\n'
        '-o issue181_pos_to_zero.gdat\n'
        '-seed 1\n'
        'begin\n'
        'set k 0\n'
        'update\n'
        'sim 1 1\n'
        'end\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(pos_to_zero)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    text = proc.stdout + proc.stderr
    assert proc.returncode == 0 and pos_to_zero_out.exists(), (proc.returncode, text)
    rows = [line.split() for line in pos_to_zero_out.read_text().splitlines()
            if line and not line.startswith('#')]
    assert float(rows[-1][1]) == 0.0, rows

    # --- Issue #185: Zero-order synthesis volume scaling ---
    # 1. NumberPerQuantityUnit is NOT applied to zero-order synthesis (matches BioNetGen Rxn.pm)
    npqu_xml = folder / 'issue185_npqu.xml'
    ET.ElementTree(load('issue185_npqu')).write(npqu_xml)
    aec_vals = []
    for seed in range(1, 26):
        out = folder / f'issue185_npqu_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(npqu_xml), '-sim', '20', '-oSteps', '20',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        aec_vals.append(float(rows[-1][1]))
    aec_mean = sum(aec_vals) / len(aec_vals)
    # Exact expectation: ks * V_EC * t = 2.5 * 4 * 20 = 200 (not 600)
    assert abs(aec_mean - 200.0) < 15.0, aec_mean

    # 2. Multi-compartment zero-order synthesis warns and applies no volume factor
    mc_xml = folder / 'issue185_multi_comp.xml'
    ET.ElementTree(load('issue185_multi_comp')).write(mc_xml)
    cec_vals = []
    for seed in range(1, 26):
        out = folder / f'issue185_mc_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(mc_xml), '-sim', '20', '-oSteps', '20',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        if seed == 1:
            assert 'multiple compartments' in proc.stderr, proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        cec_vals.append(float(rows[-1][1]))
        assert float(rows[-1][1]) == float(rows[-1][2]), rows[-1]
    cec_mean = sum(cec_vals) / len(cec_vals)
    # Exact expectation: ks * t = 2.5 * 20 = 50 (not 200)
    assert abs(cec_mean - 50.0) < 10.0, cec_mean

    # --- Issue #186: Hold fixed ($) species by component states, not by molecule type ---
    # 1. State change from fixed species + seeded free molecule in another state
    s186_xml = folder / 'issue186_state_and_seeded.xml'
    ET.ElementTree(load('issue186_state_and_seeded')).write(s186_xml)
    c1_vals = []
    for seed in range(1, 26):
        out = folder / f'issue186_s1_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(s186_xml), '-sim', '10', '-oSteps', '10',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for row in rows:
            c0, c1, _a1 = map(float, row[1:])
            assert c0 == 100.0, row
            assert c1 >= 50.0, row
        c1_vals.append(float(rows[-1][2]))
    c1_mean = sum(c1_vals) / len(c1_vals)
    # Exact expectation: 50 + 100 * 0.05 * 10 = 100.0
    assert abs(c1_mean - 100.0) < 10.0, c1_mean

    # 2. Two fixed species of one type + fixed species not in default state
    s186_2_xml = folder / 'issue186_two_fixed_and_nondefault.xml'
    ET.ElementTree(load('issue186_two_fixed_and_nondefault')).write(s186_2_xml)
    ad_vals = []
    for seed in range(1, 26):
        out = folder / f'issue186_s2_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(s186_2_xml), '-sim', '10', '-oSteps', '10',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for row in rows:
            c0, c1, d1_free, d0_free, _ad = map(float, row[1:])
            assert c0 == 100.0, row
            assert c1 == 50.0, row
            assert d1_free == 100.0, row
            assert d0_free == 0.0, row
        ad_vals.append(float(rows[-1][5]))
    ad_mean = sum(ad_vals) / len(ad_vals)
    # Exact expectation: 200 * (1 - exp(-0.001 * 100 * 10)) = 126.42
    assert abs(ad_mean - 126.42) < 10.0, ad_mean

    # 3. Fixed species with equivalent (symmetric) components
    s186_sym_xml = folder / 'issue186_symmetric.xml'
    ET.ElementTree(load('issue186_symmetric')).write(s186_sym_xml)
    c11_vals = []
    for seed in range(1, 26):
        out = folder / f'issue186_sym_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(s186_sym_xml), '-sim', '10', '-oSteps', '10',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for row in rows:
            c01, _c11 = map(float, row[1:])
            assert c01 == 100.0, row
        c11_vals.append(float(rows[-1][2]))
    c11_mean = sum(c11_vals) / len(c11_vals)
    assert c11_mean > 5.0, c11_mean

    # 4. Refuse self-bonded fixed species at load
    s186_bond_xml = folder / 'issue186_refuse_bonded.xml'
    ET.ElementTree(load('issue186_refuse_bonded')).write(s186_bond_xml)
    proc = subprocess.run(
        [BINARY, '-xml', str(s186_bond_xml), '-sim', '1', '-oSteps', '1', '-seed', '1'],
        cwd=temporary, capture_output=True, text=True, timeout=30)
    assert proc.returncode != 0, proc.stdout + proc.stderr
    assert 'has a bond' in proc.stderr, proc.stderr

    # 5. Refuse population-type fixed species at load
    s186_pop_xml = folder / 'issue186_refuse_population.xml'
    ET.ElementTree(load('issue186_refuse_population')).write(s186_pop_xml)
    proc = subprocess.run(
        [BINARY, '-xml', str(s186_pop_xml), '-sim', '1', '-oSteps', '1', '-seed', '1'],
        cwd=temporary, capture_output=True, text=True, timeout=30)
    assert proc.returncode != 0, proc.stdout + proc.stderr
    assert 'population molecule type' in proc.stderr, proc.stderr

# Issue #183: Arrhenius rule context, energy-pattern context (free site, state,
# specific partner), repeated sites (center and context), ring opening,
# cooperativity equilibrium with mixed compact/materialized rules, and live RNF
# parameter updates (Ea0, phi, and energy pattern parameters).
with tempfile.TemporaryDirectory() as temporary:
    folder = pathlib.Path(temporary)

    # 1 & 2: Rule reactant context + energy-pattern free site, state, and partner
    # context (tested on both reactant 0 / compact and reactant 1 / materialized).
    ctx_xml = folder / 'issue183_contexts.xml'
    ET.ElementTree(load('issue183_contexts')).write(ctx_xml)
    ctx_cols = [[] for _ in range(10)]
    for seed in range(1, 26):
        out = folder / f'issue183_ctx_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(ctx_xml), '-cb', '-sim', '2', '-oSteps', '2',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for i in range(10):
            ctx_cols[i].append(float(rows[-1][i + 1]))
    ctx_means = [sum(col) / len(col) for col in ctx_cols]
    exp_bond = 1000.0 * math.exp(-2.0 * math.exp(-(0.2 + 0.35 * 2.0)))   # 443.5
    exp_ctx = 1000.0 * math.exp(-2.0 * math.exp(-(0.2 + 0.35 * 3.0)))    # 563.8
    assert abs(ctx_means[0] - exp_bond) < 15.0, ctx_means  # AB1_s1 matches rule
    assert ctx_means[1] == 1000.0, ctx_means               # AB1_s0 untouched
    assert abs(ctx_means[2] - exp_bond) < 15.0, ctx_means  # A2B2C2 (c bound)
    assert abs(ctx_means[3] - exp_ctx) < 15.0, ctx_means   # A2B2 (c free)
    assert abs(ctx_means[4] - exp_ctx) < 15.0, ctx_means   # A3B3_s1
    assert abs(ctx_means[5] - exp_bond) < 15.0, ctx_means  # A3B3_s0
    assert abs(ctx_means[6] - exp_bond) < 15.0, ctx_means  # A4B4D4 (wrong partner, compact)
    assert abs(ctx_means[7] - exp_ctx) < 15.0, ctx_means   # A4B4C4 (matching partner, compact)
    assert abs(ctx_means[8] - exp_bond) < 15.0, ctx_means  # A5B5D5 (wrong partner, materialized)
    assert abs(ctx_means[9] - exp_ctx) < 15.0, ctx_means   # A5B5C5 (matching partner, materialized)

    # 3, 4 & 5: Repeated center site L(r,r), ring opening A(x!1).B(y!1)->A(x).B(y),
    # and repeated context site P(x,c,c) with 0, 1, and 2 embeddings.
    rr_xml = folder / 'issue183_repeated_and_ring.xml'
    ET.ElementTree(load('issue183_repeated_and_ring')).write(rr_xml)
    rr_cols = [[] for _ in range(6)]
    for seed in range(1, 26):
        out = folder / f'issue183_rr_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(rr_xml), '-cb', '-sim', '2', '-oSteps', '2',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert 'has no overlapping energy patterns' not in proc.stderr, proc.stderr
        rows = [line.split() for line in out.read_text().splitlines()
                if line and not line.startswith('#')]
        for i in range(6):
            rr_cols[i].append(float(rows[-1][i + 1]))
    rr_means = [sum(col) / len(col) for col in rr_cols]
    exp_lrr = 1000.0 * math.exp(-4.0 * math.exp(-(0.2 + 0.35 * 2.0)))    # 196.7
    exp_ctx2 = 1000.0 * math.exp(-2.0 * math.exp(-(0.2 + 0.35 * 4.0)))   # 667.8
    assert abs(rr_means[0] - exp_lrr) < 15.0, rr_means     # L(r,r) doubly bound
    assert abs(rr_means[1] - exp_bond) < 15.0, rr_means    # Ring opens
    assert rr_means[2] == 1000.0, rr_means                 # Chain stays intact
    assert abs(rr_means[3] - exp_bond) < 15.0, rr_means    # P(x,c,c) 0 C bound
    assert abs(rr_means[4] - exp_ctx) < 15.0, rr_means     # P(x,c,c) 1 C bound
    assert abs(rr_means[5] - exp_ctx2) < 15.0, rr_means    # P(x,c,c) 2 C bound

    # 6: Cooperativity equilibrium (exact means: AB=BC=74.68, ABC=63.63).
    coop_xml = folder / 'issue183_coop.xml'
    ET.ElementTree(load('issue183_coop')).write(coop_xml)
    ab_means, bc_means, abc_means = [], [], []
    for seed in range(1, 61):
        out = folder / f'issue183_coop_{seed}.gdat'
        proc = subprocess.run(
            [BINARY, '-xml', str(coop_xml), '-sim', '60', '-oSteps', '60',
             '-seed', str(seed), '-o', str(out)],
            cwd=temporary, capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        ab_s, bc_s, abc_s = [], [], []
        for line in out.read_text().splitlines():
            if not line or line.startswith('#'):
                continue
            parts = [float(x) for x in line.split()]
            if parts[0] >= 20.0:
                ab_s.append(parts[1])
                bc_s.append(parts[2])
                abc_s.append(parts[3])
        ab_means.append(sum(ab_s) / len(ab_s))
        bc_means.append(sum(bc_s) / len(bc_s))
        abc_means.append(sum(abc_s) / len(abc_s))
    ab_mean = sum(ab_means) / len(ab_means)
    bc_mean = sum(bc_means) / len(bc_means)
    abc_mean = sum(abc_means) / len(abc_means)
    assert abs(ab_mean - 74.68) < 0.5, (ab_mean, bc_mean, abc_mean)
    assert abs(bc_mean - 74.68) < 0.5, (ab_mean, bc_mean, abc_mean)
    assert abs(ab_mean - bc_mean) < 0.5, (ab_mean, bc_mean, abc_mean)
    assert abs(abc_mean - 63.63) < 0.5, (ab_mean, bc_mean, abc_mean)

    # 7: Setting Ea0, phi, or an energy pattern parameter in an RNF script
    # updates Arrhenius rates (both materialized BasicRxnClass and compact EnergyRxnClass).
    rnf_xml = folder / 'issue183_rnf.xml'
    ET.ElementTree(load('issue183_rnf')).write(rnf_xml)
    def run_rnf_mean_cd(label, cmds, seeds=25):
        vals = []
        for seed in range(1, seeds + 1):
            rnf_path = folder / f'issue183_rnf_{label}_{seed}.rnf'
            out_path = folder / f'issue183_rnf_{label}_{seed}.gdat'
            rnf_path.write_text(
                f'-xml {rnf_xml.name}\n-o {out_path.name}\n-seed {seed}\n'
                f'begin\n{cmds}\nend\n'
            )
            proc = subprocess.run([BINARY, '-rnf', str(rnf_path)], cwd=temporary,
                                  capture_output=True, text=True, timeout=30)
            assert proc.returncode == 0, proc.stdout + proc.stderr
            rows = [line.split() for line in out_path.read_text().splitlines()
                    if line and not line.startswith('#')]
            vals.append(float(rows[-1][2]))
        return sum(vals) / len(vals)

    cd_base = run_rnf_mean_cd('base', 'sim 0.01 1\nsim 2 2')
    cd_ea0 = run_rnf_mean_cd('ea0', 'sim 0.01 1\nset Ea0 2.5\nupdate\nsim 2 2')
    cd_phi = run_rnf_mean_cd('phi', 'sim 0.01 1\nset phi 0.9\nupdate\nsim 2 2')
    cd_gf = run_rnf_mean_cd('gf', 'sim 0.01 1\nset Gf_CD -6\nupdate\nsim 2 2')
    cd_pre = run_rnf_mean_cd('pre', 'set Ea0 2.5\nupdate\nsim 2 2')
    assert abs(cd_base - 51.2) < 5.0, cd_base
    assert abs(cd_ea0 - 91.1) < 5.0, cd_ea0
    assert abs(cd_phi - 81.6) < 5.0, cd_phi
    assert abs(cd_gf - 81.6) < 5.0, cd_gf
    assert abs(cd_pre - 91.4) < 5.0, cd_pre

    # Also verify RNF update on compact EnergyRxnClass (lowering Gf_BC shifts B.C equilibrium up).
    coop_rnf = folder / 'issue183_coop_rnf.rnf'
    coop_rnf_out = folder / 'issue183_coop_rnf.gdat'
    coop_rnf.write_text(
        f'-xml {coop_xml.name}\n-o {coop_rnf_out.name}\n-seed 1\n'
        'begin\nset Gf_BC -2\nupdate\nsim 20 2\nend\n'
    )
    proc = subprocess.run([BINARY, '-rnf', str(coop_rnf)], cwd=temporary,
                          capture_output=True, text=True, timeout=30)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    rows = [line.split() for line in coop_rnf_out.read_text().splitlines()
            if line and not line.startswith('#')]
    assert float(rows[-1][2]) >= 95.0, rows

    # 8: Bimolecular Arrhenius binding rule in a compartment of size V != 1
    # applies 1/V volume scaling (both initially and after RNF parameter update).
    comp_arr = load('issue183_rnf')
    model_el = comp_arr.find('./model')
    comps_el = ET.Element('ListOfCompartments')
    ET.SubElement(comps_el, 'Compartment', {'id': 'CP', 'spatialDimensions': '3', 'size': '5'})
    model_el.insert(1, comps_el)
    for sp in comp_arr.findall('.//ListOfSpecies/Species'):
        sp.set('compartment', 'CP')
        for m in sp.findall('./ListOfMolecules/Molecule'):
            m.set('compartment', 'CP')
    for pat in comp_arr.findall('.//ListOfReactionRules//ReactantPattern') + \
               comp_arr.findall('.//ListOfReactionRules//ProductPattern'):
        pat.set('compartment', 'CP')
        for m in pat.findall('./ListOfMolecules/Molecule'):
            m.set('compartment', 'CP')
    proc, text, _ = run(comp_arr, folder, 'issue183_comp_vol', extra=('-v',))
    assert proc.returncode == 0, (proc.returncode, text)
    m_a = re.search(r"_R1_fwd[^\n]*\ba=([0-9.eE+-]+)", text)
    assert m_a, text
    expected_a = 100.0 * 100.0 * math.exp(-(0.5 + 0.3 * 5.0)) / 5.0
    assert math.isclose(float(m_a.group(1)), expected_a, rel_tol=1e-4), (m_a.group(1), expected_a)

    # 9: Symmetric/equivalent bond-partner component state in an Arrhenius context
    # fails closed cleanly (exit code 1) instead of exiting inside TemplateMolecule (exit 4).
    sym_partner_xml = folder / 'issue183_sym_partner.xml'
    sym_partner_xml.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">\n'
        '  <model id="sym_partner">\n'
        '    <ListOfParameters>\n'
        '      <Parameter id="Ea0" type="Constant" value="0.5"/>\n'
        '      <Parameter id="phi" type="Constant" value="0.5"/>\n'
        '      <Parameter id="Gf" type="Constant" value="-1"/>\n'
        '    </ListOfParameters>\n'
        '    <ListOfMoleculeTypes>\n'
        '      <MoleculeType id="A">\n'
        '        <ListOfComponentTypes>\n'
        '          <ComponentType id="b"/>\n'
        '          <ComponentType id="x"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType>\n'
        '        </ListOfComponentTypes>\n'
        '      </MoleculeType>\n'
        '      <MoleculeType id="B">\n'
        '        <ListOfComponentTypes>\n'
        '          <ComponentType id="a"/>\n'
        '          <ComponentType id="s"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType>\n'
        '          <ComponentType id="s"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType>\n'
        '        </ListOfComponentTypes>\n'
        '      </MoleculeType>\n'
        '    </ListOfMoleculeTypes>\n'
        '    <ListOfSpecies>\n'
        '      <Species id="S1" concentration="10" name="A(b!1,x~0).B(a!1,s~1,s~0)">\n'
        '        <ListOfMolecules>\n'
        '          <Molecule id="S1_M1" name="A"><ListOfComponents><Component id="S1_M1_C1" name="b" numberOfBonds="1"/><Component id="S1_M1_C2" name="x" state="0" numberOfBonds="0"/></ListOfComponents></Molecule>\n'
        '          <Molecule id="S1_M2" name="B"><ListOfComponents><Component id="S1_M2_C1" name="a" numberOfBonds="1"/><Component id="S1_M2_C2" name="s" state="1" numberOfBonds="0"/><Component id="S1_M2_C3" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule>\n'
        '        </ListOfMolecules>\n'
        '        <ListOfBonds><Bond id="S1_B1" site1="S1_M1_C1" site2="S1_M2_C1"/></ListOfBonds>\n'
        '      </Species>\n'
        '    </ListOfSpecies>\n'
        '    <ListOfEnergyPatterns>\n'
        '      <EnergyPattern id="EP1" expression="Gf">\n'
        '        <ListOfMolecules>\n'
        '          <Molecule id="EP1_M1" name="A"><ListOfComponents><Component id="EP1_M1_C1" name="b" numberOfBonds="1"/><Component id="EP1_M1_C2" name="x" state="1" numberOfBonds="0"/></ListOfComponents></Molecule>\n'
        '          <Molecule id="EP1_M2" name="B"><ListOfComponents><Component id="EP1_M2_C1" name="a" numberOfBonds="1"/><Component id="EP1_M2_C2" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule>\n'
        '        </ListOfMolecules>\n'
        '        <ListOfBonds><Bond id="EP1_B1" site1="EP1_M1_C1" site2="EP1_M2_C1"/></ListOfBonds>\n'
        '      </EnergyPattern>\n'
        '    </ListOfEnergyPatterns>\n'
        '    <ListOfReactionRules>\n'
        '      <ReactionRule id="RR1" name="R1" symmetry_factor="1">\n'
        '        <ListOfReactantPatterns>\n'
        '          <ReactantPattern id="RR1_RP1"><ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"><ListOfComponents><Component id="RR1_RP1_C1" name="x" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ReactantPattern>\n'
        '        </ListOfReactantPatterns>\n'
        '        <ListOfProductPatterns>\n'
        '          <ProductPattern id="RR1_PP1"><ListOfMolecules><Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_C1" name="x" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ProductPattern>\n'
        '        </ListOfProductPatterns>\n'
        '        <RateLaw id="RR1_RateLaw" type="Arrhenius" totalrate="0">\n'
        '          <ListOfRateConstants><RateConstant value="phi"/><RateConstant value="Ea0"/></ListOfRateConstants>\n'
        '        </RateLaw>\n'
        '        <Map><MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/><MapItem sourceID="RR1_RP1_C1" targetID="RR1_PP1_C1"/></Map>\n'
        '        <ListOfOperations><StateChange site="RR1_RP1_C1" finalState="1"/></ListOfOperations>\n'
        '      </ReactionRule>\n'
        '    </ListOfReactionRules>\n'
        '    <ListOfObservables><Observable id="O1" name="A1" type="Molecules"><ListOfPatterns><Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"><ListOfComponents><Component id="O1_P1_C1" name="x" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></Pattern></ListOfPatterns></Observable></ListOfObservables>\n'
        '    <ListOfFunctions/>\n'
        '  </model>\n'
        '</sbml>\n'
    )
    proc = subprocess.run([BINARY, '-xml', str(sym_partner_xml), '-sim', '1', '-oSteps', '1',
                           '-seed', '1', '-o', str(folder / 'issue183_sym_partner.gdat')],
                          cwd=temporary, capture_output=True, text=True, timeout=30)
    assert proc.returncode == 1, (proc.returncode, proc.stdout + proc.stderr)
    assert 'Could not expand Arrhenius rule' in (proc.stdout + proc.stderr), proc.stdout + proc.stderr

    # Compartmental Michaelis-Menten volume scaling (default NFsim and -rm RuleMonkey mode;
    # RuleWorld/BNG3#1116): 1/Vcell must scale the finished MM propensity rather than being
    # folded into baseRate (which scales S inside the nonlinear saturation formula).
    def _mm_propensity(kcat_v, km_v, s_v, e_v, vol_v):
        if km_v == 0.0:
            return kcat_v * min(s_v, e_v) / vol_v
        b_v = s_v - km_v - e_v
        q_v = math.sqrt(b_v * b_v + 4.0 * km_v * s_v)
        sf_v = 0.5 * (b_v + q_v) if b_v >= 0.0 else (2.0 * km_v * s_v) / (q_v - b_v)
        return (kcat_v * sf_v * e_v / (km_v + sf_v)) / vol_v

    comp_mm = load('compartment_mm')
    expected_mm_a = _mm_propensity(1.0, 1.0, 1000.0, 10.0, 1000.0)
    for mode_name, extra_flags in (('default', ('-v',)), ('rm', ('-rm', '-v'))):
        proc, text, _ = run(comp_mm, folder, 'comp_mm_' + mode_name, extra=extra_flags)
        assert proc.returncode == 0, (mode_name, proc.returncode, text)
        m_a = re.search(r"ReactionClass:\s+R_mm\b[^\n]*\ba=([0-9.eE+-]+)", text)
        assert m_a, (mode_name, text)
        assert math.isclose(float(m_a.group(1)), expected_mm_a, rel_tol=1e-4), (
            mode_name, m_a.group(1), expected_mm_a
        )

    # Km == 0 singularity in a compartment must scale kcat * min(S, E) by 1 / Vcell
    # without NaN (default) or folding 1 / Vcell into S (-rm).
    comp_mm_km0 = load('compartment_mm')
    for p in comp_mm_km0.findall('.//ListOfParameters/Parameter'):
        if p.attrib.get('id') == 'Km':
            p.set('value', '0')
            p.set('expr', '0')
    expected_km0_a = _mm_propensity(1.0, 0.0, 1000.0, 10.0, 1000.0)
    for mode_name, extra_flags in (('default', ('-v',)), ('rm', ('-rm', '-v'))):
        proc, text, _ = run(comp_mm_km0, folder, 'comp_mm_km0_' + mode_name, extra=extra_flags)
        assert proc.returncode == 0, (mode_name, proc.returncode, text)
        m_a = re.search(r"ReactionClass:\s+R_mm\b[^\n]*\ba=([0-9.eE+-]+)", text)
        assert m_a, (mode_name, text)
        assert math.isclose(float(m_a.group(1)), expected_km0_a, rel_tol=1e-4), (
            mode_name, m_a.group(1), expected_km0_a
        )

    # Live RNF volume update must rescale MM's volumeConversionFactor (1 / Vcell) in both modes.
    rnf_mm_xml = folder / 'comp_mm_rnf.xml'
    ET.ElementTree(load('compartment_mm')).write(rnf_mm_xml)
    rnf_mm_script = folder / 'comp_mm_rnf.rnf'
    rnf_mm_script.write_text(
        f'-xml {rnf_mm_xml}\n'
        f'-o {folder / "comp_mm_rnf.gdat"}\n'
        '-seed 7\n'
        'begin\n'
        '  set Vcell 100\n'
        '  update\n'
        '  print rxns\n'
        '  sim 0.01 1\n'
        'end\n'
    )
    expected_updated_a = _mm_propensity(1.0, 1.0, 1000.0, 10.0, 100.0)
    for mode_name, extra_flags in (('default', ()), ('rm', ('-rm',))):
        proc = subprocess.run([BINARY, '-rnf', str(rnf_mm_script), *extra_flags],
                              cwd=temporary, capture_output=True, text=True, timeout=30)
        text = proc.stdout + proc.stderr
        assert proc.returncode == 0, (mode_name, proc.returncode, text)
        m_a = re.search(r"ReactionClass:\s+R_mm\b[^\n]*\ba=([0-9.eE+-]+)", text)
        assert m_a, (mode_name, text)
        assert math.isclose(float(m_a.group(1)), expected_updated_a, rel_tol=1e-4), (
            mode_name, m_a.group(1), expected_updated_a
        )

    # A local function that reads a system observable (G1) and a local one
    # (B_obs(x)) must refresh every molecule carrying its value when G1
    # changes, including those whose complex holds no B (#195). BNG2 ODE gives
    # A1_free(2) = 31.33 for both the species- and the molecule-tagged rule;
    # refreshing only complexes that contain a B froze the free A's at their
    # t=0 rate (A1_free ~ 0.8).
    for fixture in ('issue195', 'issue195_molecule'):
        a1_free = final_mean(load(fixture), folder, fixture, 'A1_free', seeds=60)
        assert 29.0 < a1_free < 33.5, (fixture, a1_free)
    # Two molecules of a disconnected reactant pattern must map to two distinct
    # molecules (#194). X(r~u).A(p~u).A(q~u) needs two A's in the complex; the
    # seed complex X.S.A holds one, so the rule must never fire (BNG2 finds no
    # reaction). The nested connected-to match used to clear the claims of the
    # whole complex, so the second A template took the A the first one held.
    disjoint = load('issue194')
    for seed in range(5):
        _, log, data = run(disjoint, folder, 'issue194_{0}'.format(seed), extra=('-cb',), seed=123 + seed)
        rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
        assert rows, log
        assert all(float(row[1]) == 0 for row in rows), (seed, rows)
    # An Arrhenius rule is expanded into energy-specific reactions, each with
    # its own TransformationSet; the rule's exclude_reactants and {MatchOnce}
    # must be carried onto all of them (#196).
    arr_exclude = load('issue196_exclude')
    for seed in range(3):
        _, log, data = run(arr_exclude, folder, 'issue196_exclude_{0}'.format(seed), extra=('-cb',), seed=123 + seed)
        header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
        rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
        assert rows, log
        # A(t~1) is excluded from binding (BNG2 ODE: AB1 = 0); A(t~0) binds.
        assert all(float(row[header.index('AB1')]) == 0 for row in rows), (seed, rows)
        assert float(rows[-1][header.index('AB0')]) > 90, (seed, rows)
    arr_matchonce_xml = folder / 'issue196_matchonce.xml'
    ET.ElementTree(load('issue196_matchonce')).write(arr_matchonce_xml)
    ap_values = []
    for seed in range(60):
        out = folder / 'issue196_matchonce_{0}.gdat'.format(seed)
        proc = subprocess.run([BINARY, '-xml', str(arr_matchonce_xml), '-o', str(out), '-sim', '0.3',
                               '-oSteps', '1', '-seed', str(123 + seed), '-cb'],
                              capture_output=True, text=True, timeout=30)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        lines = [line for line in out.read_text().splitlines() if line.strip()]
        header = lines[0].lstrip('# ').split()
        ap_values.append(float(lines[-1].split()[header.index('AP')]))
    ap_mean = sum(ap_values) / len(ap_values)
    # BNG2 ODE: AP(0.3) = 47.9 with {MatchOnce}; dropping it gives 78.0.
    assert 41.0 < ap_mean < 55.0, ap_mean
    # A Species pattern with a count condition counts every way of matching
    # equivalent sites (#198). BNG2: 7 complexes have A(b!+) twice (one per
    # bound site), 10 have it once; C()==2 has no equivalent sites.
    _, log, data = run(load('issue198'), folder, 'issue198', extra=('-cb',))
    header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert rows, log
    for row in rows:
        values = {name: float(row[header.index(name)]) for name in ('Q2', 'Q1', 'P2', 'C2')}
        assert values == {'Q2': 7, 'Q1': 10, 'P2': 7, 'C2': 4}, (values, log)
    # Arrhenius rate laws without any energy patterns run with dG = 0
    # (k = exp(-Ea0)) instead of failing to load (#202). BNG2 ODE for
    # A(s~U) <-> A(s~P) Arrhenius(0.5,1) from 200 A(s~U): AP(2) = 77.0.
    no_patterns = load('issue202')
    proc, log, _ = run(no_patterns, folder, 'issue202_load')
    assert proc.returncode == 0, log
    ap = final_mean(no_patterns, folder, 'issue202', 'AP', seeds=40)
    assert 71.0 < ap < 83.0, ap
    # Moving a population molecule to another compartment moves one copy, not
    # the whole population (#201). 100 copies of X leave EC at rate 0.5 each:
    # X_EC(2) = 100*exp(-1) = 36.8, and the copies are conserved.
    population_move = load('issue201')
    _, log, data = run(population_move, folder, 'issue201_rows', extra=('-cb',))
    header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
    rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
    assert rows, log
    assert all(float(row[header.index('X_EC')]) + float(row[header.index('X_CP')]) == 100 for row in rows), rows
    x_ec = final_mean(population_move, folder, 'issue201', 'X_EC', seeds=40)
    assert 32.0 < x_ec < 41.5, x_ec

    # Molecules observables with disconnected patterns count every injective
    # embedding per root molecule, while {MatchOnce} still counts once per
    # complex (#197).
    disconnected_obs = load('issue197')
    for mode_name, extra_flags in (('default', ()), ('cb', ('-cb',)), ('connect', ('-connect',))):
        proc, log, data = run(disconnected_obs, folder, f'issue197_{mode_name}', extra=extra_flags)
        assert proc.returncode == 0, (mode_name, log)
        header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
        last_row = [line.split() for line in data.splitlines() if line and not line.startswith('#')][-1]
        assert float(last_row[header.index('A_pair')]) == 60.0, (mode_name, last_row)
        assert float(last_row[header.index('AB')]) == 20.0, (mode_name, last_row)
        assert float(last_row[header.index('A_pair_once')]) == 10.0, (mode_name, last_row)
    # A composite function calling one-argument local functions (including
    # identifier-prefix pairs g/g2) must resolve nested CompositeFunction calls
    # and run without aborting (#200).  With Btot(x)=0 on free A(s~0),
    # f_sum(x) = g(x) + g2(x) = 1 + 2 = 3, so at t=0.5 (first output step of
    # -sim 2 -oSteps 4), A1(0.5) = 100*(1 - exp(-1.5)) = 77.7.
    nested_local = load('issue200')
    a1_vals = []
    for s_idx in range(40):
        proc, log, data = run(nested_local, folder, f'issue200_{s_idx}',
                              extra=('-cb',), seed=1 + s_idx)
        assert proc.returncode == 0, log
        header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
        rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
        assert len(rows) >= 2, rows
        a1_vals.append(float(rows[1][header.index('A1')]))
    a1_mean = sum(a1_vals) / len(a1_vals)
    assert 73.0 < a1_mean < 82.0, a1_mean

    # TotalRate rules must not lose rate to null-event rejections (ring
    # unbinding that fails '+' product molecularity, or 2-copy homodimer
    # self-pairing) (#199).  At t=1 (rows[2] of -sim 2 -oSteps 4):
    # - 10 linear dimers unbinding at TotalRate 5 among 90 rings: E[FreeA(1)] ~= 4.99
    #   (master gave ~0.43 due to 90% null-event rejection).
    # - 2 copies of C(b) binding at TotalRate 1: E[FreeC(1)] = 2*exp(-1) = 0.736
    #   (master gave ~1.24 due to 50% self-pairing rejection).
    totalrate_model = load('issue199')
    free_a_vals, free_c_vals = [], []
    for s_idx in range(100):
        proc, log, data = run(totalrate_model, folder, f'issue199_{s_idx}',
                              extra=('-cb',), seed=1 + s_idx)
        assert proc.returncode == 0, log
        header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
        rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
        assert len(rows) >= 3, rows
        free_a_vals.append(float(rows[2][header.index('FreeA')]))
        free_c_vals.append(float(rows[2][header.index('FreeC')]))
    free_a_mean = sum(free_a_vals) / len(free_a_vals)
    free_c_mean = sum(free_c_vals) / len(free_c_vals)
    assert 4.0 < free_a_mean < 6.0, free_a_mean
    assert 0.50 < free_c_mean < 0.98, free_c_mean

    # Rules that break a bond or delete a molecule and bind the vacated site in
    # the same firing must execute unbindings and deletions before bindings,
    # regardless of reactant order (#218 and #22).
    bond_move = load('issue218')
    for mode_name, extra in (('default', ()), ('cb', ('-cb',)), ('connect', ('-connect',))):
        proc, log, data = run(bond_move, folder, f'issue218_{mode_name}', extra=extra, seed=1)
        assert proc.returncode == 0, (mode_name, log)
        header = next(line.lstrip('# ').split() for line in data.splitlines() if line.startswith('#'))
        rows = [line.split() for line in data.splitlines() if line and not line.startswith('#')]
        assert len(rows) >= 2, (mode_name, rows)
        for row in rows:
            vals = {k: float(row[header.index(k)]) for k in header[1:]}
            assert vals['FreeA'] == 0.0 and vals['AB'] + vals['AZ'] == 200.0, (mode_name, vals)
            assert vals['FreeD'] == 0.0 and vals['FreeE'] == 0.0 and vals['DE'] + vals['DCE'] == 200.0, (mode_name, vals)
            assert vals['FreeE1'] == 0.0 and vals['FreeP'] == 0.0 and vals['E1XY'] + vals['E1PQ'] == 200.0, (mode_name, vals)
        last = {k: float(rows[-1][header.index(k)]) for k in header[1:]}
        assert last['AZ'] > 150.0, (mode_name, last)
        assert last['DCE'] > 150.0, (mode_name, last)
        assert last['E1PQ'] > 30.0, (mode_name, last)

print('XML regressions passed: Arrhenius numeric rates/directions, RT rescaling, invalid/nonfinite energy and rate refusal, '
      'mixed-scope refresh, compartment inheritance/override, -connect parity, unknown compartments, and a rate law '
      'dividing by an observable a firing empties, a negative composite rate law refused without a crash, non-integer seed amounts rounded, '
      '{MatchOnce} Molecules observables counted once per complex, with molecules added between firings and '
      'population and compartment changes counted, the binary output header, the matches of patterns '
      'through a repeated site, with and without tags, and with molecules a rule leaves as they are, rate '
      'laws not computed while setup or a reset counts molecules, a function rate law on a bimolecular rule '
      'in a compartment, a nonzero exit status when an error stops the run, a local function of '
      'species scope read at the head molecule of each match and kept current when the rate law also reads one '
      'of molecule scope, -no-bscb fixed-species replenish (#178), compare() profiler fast-path (#177), '
      'molecule-scope RNF set/update refresh (#176), newly synthesized species-scope local functions (#175), '
      'deferred fixed-species replenish and addConcentration (#167), compartmental -ss output (#159), '
      'cached distinct-complex DOR context counting (#156), compartment sizeParameter load order (#105), '
      'distant-split per-complex refresh + an2 -connect parity (#116), negative/NaN elementary rate '
      'constants refused at load and on parameter update (#181), zero-order synthesis volume conversion (#185), '
      'species-level fixed ($) species handling (#186), Arrhenius rule/energy-pattern contexts, repeated sites, '
      'ring opening, cooperativity equilibrium, and live RNF parameter updates (#183), and compartmental '
      'Michaelis-Menten volume scaling in default and -rm modes (RuleWorld/BNG3#1116).')
print('XML regressions passed (#195): local functions reading a system observable refresh complexes without the local observable molecules.')
print('XML regressions passed (#194): two molecules of a disconnected reactant pattern map to two distinct molecules.')
print('XML regressions passed (#196): Arrhenius expansion keeps exclude_reactants and {MatchOnce}.')
print('XML regressions passed (#198): Species count conditions count every match of equivalent sites.')
print('XML regressions passed (#202): Arrhenius rate laws without energy patterns.')
print('XML regressions passed (#201): moving a population molecule moves one copy.')
print('XML regressions passed (#197): disconnected Molecules observables count every embedding.')
print('XML regressions passed (#200): nested composite local function calls resolve cleanly.')
print('XML regressions passed (#199): TotalRate rules sample valid matches without null-event thinning.')
print('XML regressions passed (#218, #22): unbindings and deletions run before bindings regardless of reactant order.')
subprocess.run([sys.executable, str(pathlib.Path(__file__).with_name('check_issue215.py')), BINARY], check=True)
