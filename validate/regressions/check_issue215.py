#!/usr/bin/env python3
"""Focused XML regression tests for RuleWorld/nfsim#215."""

import os
import subprocess
import sys
import tempfile


def run_xml(nfsim, xml_text, folder, name, extra=(), seed=1, sim=10, osteps=10):
    xml_path = os.path.join(folder, f'{name}.xml')
    out_path = os.path.join(folder, f'{name}.gdat')
    with open(xml_path, 'w') as fh:
        fh.write(xml_text)
    cmd = [
        nfsim, '-xml', xml_path, '-o', out_path,
        '-sim', str(sim), '-oSteps', str(osteps), '-seed', str(seed),
        *extra,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    data = open(out_path).read() if os.path.exists(out_path) else ''
    return proc, proc.stdout + proc.stderr, data


def parse_last_row(data):
    header = next(
        line.lstrip('# ').split()
        for line in data.splitlines()
        if line.startswith('#')
    )
    rows = [
        line.split()
        for line in data.splitlines()
        if line and not line.startswith('#')
    ]
    return header, rows, {h: float(rows[-1][i]) for i, h in enumerate(header)}


def check_item1_call_cycle_and_no_local_fn(nfsim, folder):
    # 1a. Call cycle in XML must be refused cleanly (exit 1, no stack overflow).
    cycle_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="cycle_test">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"/>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A()" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"/></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R1" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"/></ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns/>
        <RateLaw id="RR1_RateLaw" type="Function" name="c" totalrate="0"/>
        <Map/>
        <ListOfOperations><Delete id="RR1_RP1_M1" DeleteMolecules="1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Atot" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"/></ListOfMolecules></Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions>
      <Function id="c">
        <ListOfReferences><Reference name="d" type="Function"/></ListOfReferences>
        <Expression> 2*d </Expression>
      </Function>
      <Function id="d">
        <ListOfReferences><Reference name="c" type="Function"/></ListOfReferences>
        <Expression> 0.5*c </Expression>
      </Function>
    </ListOfFunctions>
  </model>
</sbml>
"""
    proc, log, _ = run_xml(nfsim, cycle_xml, folder, 'item1_cycle', sim=1, osteps=1)
    assert proc.returncode != 0, ('call cycle should be refused', log)
    assert 'calls itself' in log, log

    # 1b. Tagged rate law that reads no local function must be refused cleanly.
    tagged_no_local_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="tagged_no_local">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="0.1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes><ComponentType id="s"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType></ListOfComponentTypes></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A(s~0)" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"><ListOfComponents><Component id="S1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R1" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules><Molecule id="RR1_RP1_M1" name="A" label="x"><ListOfComponents><Component id="RR1_RP1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules><Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Function" name="hh" totalrate="0">
          <ListOfArguments><Argument id="x" type="ObjectReference" value="RR1_RP1_M1"/></ListOfArguments>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
        </Map>
        <ListOfOperations><StateChange site="RR1_RP1_M1_C1" finalState="1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="A1" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"><ListOfComponents><Component id="O1_P1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions>
      <Function id="g">
        <ListOfReferences><Reference name="A1" type="Observable"/></ListOfReferences>
        <Expression> 1 + A1 </Expression>
      </Function>
      <Function id="hh">
        <ListOfArguments><Argument id="x"/></ListOfArguments>
        <ListOfReferences>
          <Reference name="k" type="Constant"/>
          <Reference name="g" type="Function"/>
        </ListOfReferences>
        <Expression> k * g </Expression>
      </Function>
    </ListOfFunctions>
  </model>
</sbml>
"""
    proc, log, _ = run_xml(nfsim, tagged_no_local_xml, folder, 'item1_no_local', sim=1, osteps=1)
    assert proc.returncode != 0, ('tagged rate law with no local function should be refused', log)
    assert 'reads no local function' in log, log


def check_item4_negative_local_rate(nfsim, folder):
    neg_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="neg_local">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes><ComponentType id="s"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType></ListOfComponentTypes></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A(s~0)" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"><ListOfComponents><Component id="S1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R_neg" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules><Molecule id="RR1_RP1_M1" name="A" label="x"><ListOfComponents><Component id="RR1_RP1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules><Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Function" name="_rateLaw1" totalrate="0">
          <ListOfArguments><Argument id="x" type="ObjectReference" value="RR1_RP1_M1"/></ListOfArguments>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
        </Map>
        <ListOfOperations><StateChange site="RR1_RP1_M1_C1" finalState="1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="A0" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"><ListOfComponents><Component id="O1_P1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></Pattern>
        </ListOfPatterns>
      </Observable>
      <Observable id="O2" name="A1" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O2_P1"><ListOfMolecules><Molecule id="O2_P1_M1" name="A"><ListOfComponents><Component id="O2_P1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions>
      <Function id="fA">
        <ListOfArguments><Argument id="x"/></ListOfArguments>
        <ListOfReferences>
          <Reference name="k" type="Constant"/>
          <Reference name="A0" type="Observable"/>
          <Reference name="A1" type="Observable"/>
        </ListOfReferences>
        <Expression> k*(1+A0(x))*(1.5-A1) </Expression>
      </Function>
      <Function id="_rateLaw1">
        <ListOfArguments><Argument id="x"/></ListOfArguments>
        <ListOfReferences>
          <Reference name="fA" type="Function"/>
        </ListOfReferences>
        <Expression> fA(x) </Expression>
      </Function>
    </ListOfFunctions>
  </model>
</sbml>
"""
    proc, log, _ = run_xml(nfsim, neg_xml, folder, 'item4_neg_local', sim=10, osteps=10)
    assert proc.returncode != 0, ('negative local-function rate should fail', log)
    assert 'cannot be negative' in log, log


def check_item5_nan_propensity(nfsim, folder):
    nan_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="nan_prop">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="-1"/>
      <Parameter id="k1" type="Constant" value="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"/>
      <MoleculeType id="B"/>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="100" name="A()" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"/></ListOfMolecules>
      </Species>
      <Species id="S2" concentration="10" name="B()" Fixed="0">
        <ListOfMolecules><Molecule id="S2_M1" name="B"/></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R_decay_A" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1"><ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"/></ListOfMolecules></ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns/>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0"><ListOfRateConstants><RateConstant value="k1"/></ListOfRateConstants></RateLaw>
        <Map/>
        <ListOfOperations><Delete id="RR1_RP1_M1" DeleteMolecules="1"/></ListOfOperations>
      </ReactionRule>
      <ReactionRule id="RR2" name="R_nan_B" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR2_RP1"><ListOfMolecules><Molecule id="RR2_RP1_M1" name="B"/></ListOfMolecules></ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns/>
        <RateLaw id="RR2_RateLaw" type="Function" name="g" totalrate="0"/>
        <Map/>
        <ListOfOperations><Delete id="RR2_RP1_M1" DeleteMolecules="1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Atot" type="Molecules">
        <ListOfPatterns><Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"/></ListOfMolecules></Pattern></ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions>
      <Function id="g">
        <ListOfReferences><Reference name="k" type="Constant"/></ListOfReferences>
        <Expression> sqrt(k) </Expression>
      </Function>
    </ListOfFunctions>
  </model>
</sbml>
"""
    proc, log, _ = run_xml(nfsim, nan_xml, folder, 'item5_nan', sim=5, osteps=5)
    assert proc.returncode != 0, ('NaN propensity should fail nonzero', log)
    assert 'non-finite propensity' in log and 'R_nan_B' in log, log


def check_item9_product_filters(nfsim, folder):
    # State change A(s~0) -> A(s~1) with:
    # (a) ListOfIncludeProducts id="RR1_PP1" matching A(s~1): MUST fire (all 50 convert at k=10, t=5).
    # (b) ListOfExcludeProducts id="RR1_PP1" matching A(s~1): MUST NOT fire (0 convert).
    def make_xml(filter_tag):
        return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="prod_filter_{filter_tag}">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="10"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes><ComponentType id="s"><ListOfAllowedStates><AllowedState id="0"/><AllowedState id="1"/></ListOfAllowedStates></ComponentType></ListOfComponentTypes></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="50" name="A(s~0)" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"><ListOfComponents><Component id="S1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="R1" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"><ListOfComponents><Component id="RR1_RP1_M1_C1" name="s" state="0" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules><Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <{filter_tag} id="RR1_PP1">
          <Pattern id="RR1_PP1_F1">
            <ListOfMolecules><Molecule id="RR1_PP1_F1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_F1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
          </Pattern>
        </{filter_tag}>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0"><ListOfRateConstants><RateConstant value="k"/></ListOfRateConstants></RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
        </Map>
        <ListOfOperations><StateChange site="RR1_RP1_M1_C1" finalState="1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="A1" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"><ListOfComponents><Component id="O1_P1_M1_C1" name="s" state="1" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
    proc_inc, log_inc, data_inc = run_xml(nfsim, make_xml('ListOfIncludeProducts'), folder, 'item9_inc', sim=5, osteps=5)
    assert proc_inc.returncode == 0, log_inc
    _, _, last_inc = parse_last_row(data_inc)
    assert last_inc['A1'] == 50.0, ('include_products on post-transform state should allow all 50', last_inc)

    proc_exc, log_exc, data_exc = run_xml(nfsim, make_xml('ListOfExcludeProducts'), folder, 'item9_exc', sim=5, osteps=5)
    assert proc_exc.returncode == 0, log_exc
    _, _, last_exc = parse_last_row(data_exc)
    assert last_exc['A1'] == 0.0, ('exclude_products on post-transform state should block all', last_exc)


def check_item11_unseeded_population(nfsim, folder):
    pop_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="unseeded_pop">
    <ListOfParameters>
      <Parameter id="k" type="Constant" value="10"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="P" population="1"/>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies/>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="SynthP" symmetry_factor="1">
        <ListOfReactantPatterns/>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules><Molecule id="RR1_PP1_M1" name="P"/></ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0"><ListOfRateConstants><RateConstant value="k"/></ListOfRateConstants></RateLaw>
        <Map/>
        <ListOfOperations><Add id="RR1_PP1_M1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Ptot" type="Molecules">
        <ListOfPatterns><Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="P"/></ListOfMolecules></Pattern></ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
    proc, log, data = run_xml(nfsim, pop_xml, folder, 'item11_pop', sim=5, osteps=5)
    assert proc.returncode == 0, ('unseeded population synthesis should succeed', log)
    _, _, last = parse_last_row(data)
    assert last['Ptot'] > 20.0, last


def check_item12_double_dot_model_id(nfsim, folder):
    dot_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="egfr.v1..2">
    <ListOfParameters><Parameter id="k" type="Constant" value="1"/></ListOfParameters>
    <ListOfMoleculeTypes><MoleculeType id="A"/></ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A()" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"/></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules/>
    <ListOfObservables>
      <Observable id="O1" name="Atot" type="Molecules">
        <ListOfPatterns><Pattern id="O1_P1"><ListOfMolecules><Molecule id="O1_P1_M1" name="A"/></ListOfMolecules></Pattern></ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
    # With explicit -o, model id containing ".." must succeed.
    proc, log, data = run_xml(nfsim, dot_xml, folder, 'item12_dots', sim=1, osteps=1)
    assert proc.returncode == 0, ('model id with ".." should run when -o is given', log)
    _, _, last = parse_last_row(data)
    assert last['Atot'] == 10.0, last


def check_item14_disconnected_energy_pattern(nfsim, folder):
    ep_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="disconn_ep">
    <ListOfParameters>
      <Parameter id="phi" type="Constant" value="0.5"/>
      <Parameter id="Ea" type="Constant" value="0"/>
      <Parameter id="dG" type="Constant" value="-2"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes><ComponentType id="b"/><ComponentType id="c"/></ListOfComponentTypes></MoleculeType>
      <MoleculeType id="B"><ListOfComponentTypes><ComponentType id="a"/></ListOfComponentTypes></MoleculeType>
      <MoleculeType id="C"><ListOfComponentTypes><ComponentType id="a"/></ListOfComponentTypes></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="10" name="A(b,c)" Fixed="0">
        <ListOfMolecules><Molecule id="S1_M1" name="A"><ListOfComponents><Component id="S1_M1_C1" name="b" numberOfBonds="0"/><Component id="S1_M1_C2" name="c" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
      </Species>
      <Species id="S2" concentration="10" name="B(a)" Fixed="0">
        <ListOfMolecules><Molecule id="S2_M1" name="B"><ListOfComponents><Component id="S2_M1_C1" name="a" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="BindAB" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1"><ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"><ListOfComponents><Component id="RR1_RP1_M1_C1" name="b" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ReactantPattern>
          <ReactantPattern id="RR1_RP2"><ListOfMolecules><Molecule id="RR1_RP2_M1" name="B"><ListOfComponents><Component id="RR1_RP2_M1_C1" name="a" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_M1_C1" name="b" numberOfBonds="1"/></ListOfComponents></Molecule>
              <Molecule id="RR1_PP1_M2" name="B"><ListOfComponents><Component id="RR1_PP1_M2_C1" name="a" numberOfBonds="1"/></ListOfComponents></Molecule>
            </ListOfMolecules>
            <ListOfBonds><Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C1" site2="RR1_PP1_M2_C1"/></ListOfBonds>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Arrhenius" totalrate="0"><ListOfRateConstants><RateConstant value="phi"/><RateConstant value="Ea"/></ListOfRateConstants></RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP2_M1" targetID="RR1_PP1_M2"/>
          <MapItem sourceID="RR1_RP2_M1_C1" targetID="RR1_PP1_M2_C1"/>
        </Map>
        <ListOfOperations><AddBond site1="RR1_RP1_M1_C1" site2="RR1_RP2_M1_C1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfEnergyPatterns>
      <EnergyPattern id="EP1" expression="dG">
        <Pattern id="EP1_P1">
          <ListOfMolecules>
            <Molecule id="EP1_P1_M1" name="B"/>
            <Molecule id="EP1_P1_M2" name="C"/>
          </ListOfMolecules>
        </Pattern>
      </EnergyPattern>
    </ListOfEnergyPatterns>
    <ListOfObservables/>
    <ListOfFunctions/>
  </model>
</sbml>
"""
    proc, log, _ = run_xml(nfsim, ep_xml, folder, 'item14_disconn_ep', sim=1, osteps=1)
    assert proc.returncode != 0, ('disconnected energy pattern B().C() should be refused', log)


def check_item17_non_touching_compartment_bonds(nfsim, folder):
    # A(b,c)@CP bound to B(a)@PM sits in a PM-anchored complex; C(a)@EC must NOT bind A(c)@CP.
    comp_xml = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="comp_bond_touch">
    <ListOfParameters><Parameter id="k" type="Constant" value="1"/></ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A"><ListOfComponentTypes><ComponentType id="b"/><ComponentType id="c"/></ListOfComponentTypes></MoleculeType>
      <MoleculeType id="B"><ListOfComponentTypes><ComponentType id="a"/></ListOfComponentTypes></MoleculeType>
      <MoleculeType id="C"><ListOfComponentTypes><ComponentType id="a"/></ListOfComponentTypes></MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments>
      <compartment id="EC" spatialDimensions="3" size="1"/>
      <compartment id="PM" spatialDimensions="2" size="1" outside="EC"/>
      <compartment id="CP" spatialDimensions="3" size="1" outside="PM"/>
    </ListOfCompartments>
    <ListOfSpecies>
      <Species id="S1" concentration="20" name="A(b!1,c)@CP.B(a!1)@PM" Fixed="0">
        <ListOfMolecules>
          <Molecule id="S1_M1" name="A" compartment="CP"><ListOfComponents><Component id="S1_M1_C1" name="b" numberOfBonds="1"/><Component id="S1_M1_C2" name="c" numberOfBonds="0"/></ListOfComponents></Molecule>
          <Molecule id="S1_M2" name="B" compartment="PM"><ListOfComponents><Component id="S1_M2_C1" name="a" numberOfBonds="1"/></ListOfComponents></Molecule>
        </ListOfMolecules>
        <ListOfBonds><Bond id="S1_B1" site1="S1_M1_C1" site2="S1_M2_C1"/></ListOfBonds>
      </Species>
      <Species id="S2" concentration="20" name="C(a)@EC" Fixed="0">
        <ListOfMolecules>
          <Molecule id="S2_M1" name="C" compartment="EC"><ListOfComponents><Component id="S2_M1_C1" name="a" numberOfBonds="0"/></ListOfComponents></Molecule>
        </ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="BindAC" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1"><ListOfMolecules><Molecule id="RR1_RP1_M1" name="A"><ListOfComponents><Component id="RR1_RP1_M1_C1" name="c" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ReactantPattern>
          <ReactantPattern id="RR1_RP2"><ListOfMolecules><Molecule id="RR1_RP2_M1" name="C"><ListOfComponents><Component id="RR1_RP2_M1_C1" name="a" numberOfBonds="0"/></ListOfComponents></Molecule></ListOfMolecules></ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="A"><ListOfComponents><Component id="RR1_PP1_M1_C1" name="c" numberOfBonds="1"/></ListOfComponents></Molecule>
              <Molecule id="RR1_PP1_M2" name="C"><ListOfComponents><Component id="RR1_PP1_M2_C1" name="a" numberOfBonds="1"/></ListOfComponents></Molecule>
            </ListOfMolecules>
            <ListOfBonds><Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C1" site2="RR1_PP1_M2_C1"/></ListOfBonds>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0"><ListOfRateConstants><RateConstant value="k"/></ListOfRateConstants></RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP2_M1" targetID="RR1_PP1_M2"/>
          <MapItem sourceID="RR1_RP2_M1_C1" targetID="RR1_PP1_M2_C1"/>
        </Map>
        <ListOfOperations><AddBond site1="RR1_RP1_M1_C1" site2="RR1_RP2_M1_C1"/></ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="AC_illegal" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A" compartment="CP"><ListOfComponents><Component id="O1_P1_M1_C1" name="c" numberOfBonds="1"/></ListOfComponents></Molecule>
              <Molecule id="O1_P1_M2" name="C" compartment="EC"><ListOfComponents><Component id="O1_P1_M2_C1" name="a" numberOfBonds="1"/></ListOfComponents></Molecule>
            </ListOfMolecules>
            <ListOfBonds><Bond id="O1_P1_B1" site1="O1_P1_M1_C1" site2="O1_P1_M2_C1"/></ListOfBonds>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
    proc, log, data = run_xml(nfsim, comp_xml, folder, 'item17_comp_bond', extra=('-cb',), sim=5, osteps=5)
    assert proc.returncode == 0, log
    _, _, last = parse_last_row(data)
    assert last['AC_illegal'] == 0.0, ('EC and CP do not touch; illegal bond must not form', last)


def main():
    if len(sys.argv) < 2:
        print('Usage: check_issue215.py <path-to-NFsim>', file=sys.stderr)
        sys.exit(2)
    nfsim = sys.argv[1]
    with tempfile.TemporaryDirectory() as folder:
        check_item1_call_cycle_and_no_local_fn(nfsim, folder)
        check_item4_negative_local_rate(nfsim, folder)
        check_item5_nan_propensity(nfsim, folder)
        check_item9_product_filters(nfsim, folder)
        check_item11_unseeded_population(nfsim, folder)
        check_item12_double_dot_model_id(nfsim, folder)
        check_item14_disconnected_energy_pattern(nfsim, folder)
        check_item17_non_touching_compartment_bonds(nfsim, folder)
    print('XML regressions passed (#215): call cycles, tagged non-local rate laws, negative local rates, '
          'NaN propensities, post-transform include/exclude_products, unseeded populations, '
          'model IDs with "..", disconnected energy patterns, and non-adjacent compartment bonds.')


if __name__ == '__main__':
    main()
