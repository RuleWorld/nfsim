import unittest
import os
import numpy as np
import subprocess
import re
import fnmatch
import sys
import tempfile
try:
    import bionetgen
except ImportError:
    bionetgen = None

nIterations = 30
nfsimPrePath = ".."
mfolder = "./basicModels"
targetedTests = {
    # Known noisy models get an extra targeted pass with more attempts.
    "16": {"iterations": 60, "seed_offset": 160000, "tol": 0.5},
    "18": {"iterations": 30, "seed_offset": 100000},
    "19": {"iterations": 30, "seed_offset": 200000},
}
if os.name == "nt":
    nfsimPath = os.path.join(nfsimPrePath, "build", "NFsim.exe")
else:
    nfsimPath = os.path.join(nfsimPrePath, "build", "NFsim")

# Extra NFsim options applied to every run of the suite, e.g.
# NFSIM_EXTRA_OPTIONS="-connect" to validate the connectivity-based update.
extraRunOptions = os.environ.get("NFSIM_EXTRA_OPTIONS", "").split()


def withExtraRunOptions(runOptions, skipOptions=()):
    # Keep each extra option together with the values that follow it, so that
    # "-utl 3" is added or skipped as a whole. Skip options the run already
    # sets and any listed in skipOptions.
    groups = []
    for token in extraRunOptions:
        if token.startswith("-") or not groups:
            groups.append([token])
        else:
            groups[-1].append(token)
    added = []
    for group in groups:
        if group[0] in runOptions or group[0] in skipOptions:
            continue
        added.extend(group)
    return runOptions + added


class ParametrizedTestCase(unittest.TestCase):
    """TestCase classes that want to be parametrized should
    inherit from this class.
    """

    def __init__(self, methodName="runTest", param=None):
        super(ParametrizedTestCase, self).__init__(methodName)
        self.param = param

    @staticmethod
    def parametrize(testcase_klass, param=None):
        """Create a suite containing all tests taken from the given
        subclass, passing them the parameter 'param'.
        """
        testloader = unittest.TestLoader()
        testnames = testloader.getTestCaseNames(testcase_klass)
        suite = unittest.TestSuite()
        for name in testnames:
            suite.addTest(testcase_klass(name, param=param))
        return suite


def loadResults(fileName, split):
    try:
        with open(fileName) as dataInput:
            timeCourse = []
            # remove spaces
            line = dataInput.readline().strip()
            headers = re.sub(r"\s+", " ", line).split(split)

            for line in dataInput:
                nline = re.sub(r"\s+", " ", line.strip()).split(" ")
                try:
                    timeCourse.append([float(x) for x in nline])
                except:
                    print("++++", nline)
        return headers, np.array(timeCourse)
    except IOError:
        print("no file")
        return [], np.array([])


class TestNFSimFile(ParametrizedTestCase):
    def BNGtrajectoryGeneration(self, outputDirectory, fileNumber):
        bngFileName = os.path.join(outputDirectory, "v{0}.bngl".format(fileNumber))
        bionetgen.run(bngFileName, out=outputDirectory, suppress=True)

    def NFsimtrajectoryGeneration(
        self, outputDirectory, fileNumber, runOptions, seed=None
    ):
        runOptions = [x.strip() for x in runOptions.split(" ") if x.strip()]
        if seed is not None and "-seed" not in runOptions:
            runOptions = runOptions + ["-seed", str(seed)]
        runOptions = withExtraRunOptions(runOptions)
        with open(os.devnull, "w") as fnull:
            subprocess.check_call(
                [
                    nfsimPath,
                    "-xml",
                    os.path.join(outputDirectory, "v{0}.xml".format(fileNumber)),
                    "-o",
                    os.path.join(outputDirectory, "v{0}_nf.gdat".format(fileNumber)),
                ]
                + runOptions,
                stdout=fnull,
            )

    def _seed_for_iteration(self, index):
        try:
            modelNum = int(self.param["num"])
        except ValueError:
            modelNum = sum([ord(x) for x in str(self.param["num"])])
        seedOffset = int(self.param.get("seed_offset", 0))
        return seedOffset + (modelNum * 1000) + index + 1

    def loadConfigurationFile(self, outputDirectory, fileNumber):
        with open(
            os.path.join(outputDirectory, "r{0}.txt").format(fileNumber), "r"
        ) as f:
            return f.readlines()

    def test_nfsim(self):
        tol = float(self.param.get("tol", 0.35))
        (modelName, runOptions) = self.loadConfigurationFile(
            self.param["odir"], self.param["num"]
        )
        runTag = self.param.get("tag", "default")
        if runTag == "default":
            print(f"Processing model r{self.param['num']}.txt: {modelName.strip()}")
        else:
            print(
                f"Processing model r{self.param['num']}.txt ({runTag}): {modelName.strip()}"
            )
        # here we decide if this is a NFsim only run or not
        if modelName.startswith("NFSIM ONLY"):
            seed = self._seed_for_iteration(0)
            self.BNGtrajectoryGeneration(self.param["odir"], self.param["num"])
            self.NFsimtrajectoryGeneration(
                self.param["odir"], self.param["num"], runOptions, seed=seed
            )
            nfh, nf = loadResults(
                os.path.join(
                    self.param["odir"], "v{0}_nf.gdat".format(self.param["num"])
                ),
                " ",
            )
            # here we just need to make sure we managed to get here without errors
            # assert len(nf) > 0
            self.assertTrue(len(nf) > 0 if type(nf) is list else nf.size > 0)
        else:
            bad = np.array([1])
            lastSeed = None
            for index in range(self.param["iterations"]):
                seed = self._seed_for_iteration(index)
                lastSeed = seed
                print(f"Iteration {index + 1} (seed={seed})")
                self.BNGtrajectoryGeneration(self.param["odir"], self.param["num"])
                self.NFsimtrajectoryGeneration(
                    self.param["odir"], self.param["num"], runOptions, seed=seed
                )
                odeh, ode = loadResults(
                    os.path.join(
                        self.param["odir"], "v{0}_ode.gdat".format(self.param["num"])
                    ),
                    " ",
                )
                ssah, ssa = loadResults(
                    os.path.join(
                        self.param["odir"], "v{0}_ssa.gdat".format(self.param["num"])
                    ),
                    " ",
                )
                nfh, nf = loadResults(
                    os.path.join(
                        self.param["odir"], "v{0}_nf.gdat".format(self.param["num"])
                    ),
                    " ",
                )

                # square root difference per iteration
                ssaDiff = (
                    pow(sum(pow(ode[:, 1:] - ssa[:, 1:], 2)), 0.5)
                    if len(ode) > 0 and len(ssa) > 0
                    else 0
                )
                nfDiff = (
                    pow(sum(pow(ode[:, 1:] - nf[:, 1:], 2)), 0.5)
                    if len(ode) > 0 and len(nf) > 0
                    else 0
                )
                rdiff = nfDiff - ssaDiff - (tol * ssaDiff)
                bad = np.where(rdiff > 0)[0]
                if bad.size > 0:
                    print(
                        f"Observables {bad + 1} did not pass at seed={seed}. Trying again"
                    )
                else:
                    print("Check passed.")
                    break
            self.assertTrue(
                bad.size == 0,
                f"Model r{self.param['num']} failed after {self.param['iterations']} deterministic seeds; "
                f"last seed={lastSeed}, failing observables={bad + 1}",
            )


def getTests(directory):
    """
    Gets a list of bngl files that could be correctly translated in a given 'directory'
    """
    matches = []
    for root, dirnames, filenames in os.walk(directory):
        for filename in fnmatch.filter(filenames, "*txt"):
            matches.append("".join(filename.split(".")[0][1:]))
    return sorted(matches)


class TestIssueRegressions(unittest.TestCase):
    def _load_gdat(self, filePath):
        with open(filePath, "r") as f:
            headerLine = re.sub(r"\s+", " ", f.readline().strip())
        headers = [h for h in headerLine.split(" ") if h and h != "#"]
        data = np.loadtxt(filePath, comments="#")
        if data.ndim == 1:
            data = data.reshape(1, -1)
        # Keep only headers that correspond to numeric columns in data.
        if len(headers) > data.shape[1]:
            headers = headers[-data.shape[1] :]
        return headers, data

    def _bng_generate(self, outputDirectory, fileNumber):
        xmlFileName = os.path.join(outputDirectory, "v{0}.xml".format(fileNumber))
        if os.path.exists(xmlFileName):
            # already generated, no need to rerun BNG
            return
        if bionetgen is None:
            self.fail("bionetgen Python package is required to generate XML fixtures")

        bngFileName = os.path.join(outputDirectory, "v{0}.bngl".format(fileNumber))
        bionetgen.run(bngFileName, out=outputDirectory, suppress=True)

    def _run_nfsim_xml(self, xmlPath, outputPath, runOptions, expect_success=True,
                       skipExtraOptions=()):
        runOptions = [x.strip() for x in runOptions.split(" ") if x.strip()]
        runOptions = withExtraRunOptions(runOptions, skipExtraOptions)
        if os.path.exists(outputPath):
            os.remove(outputPath)
        with open(os.devnull, "w") as fnull:
            result = subprocess.run(
                [nfsimPath, "-xml", xmlPath, "-o", outputPath] + runOptions,
                stdout=fnull,
                stderr=fnull,
            )
        if expect_success:
            self.assertEqual(
                result.returncode, 0, f"NFsim failed for XML fixture {xmlPath}"
            )
            self.assertTrue(
                os.path.exists(outputPath),
                f"NFsim did not create expected output file for {xmlPath}",
            )
        else:
            self.assertTrue(
                result.returncode != 0 or not os.path.exists(outputPath),
                f"NFsim unexpectedly succeeded for XML fixture {xmlPath}",
            )
        return result

    def _run_nfsim(self, outputDirectory, fileNumber, runOptions):
        self._run_nfsim_xml(
            os.path.join(outputDirectory, "v{0}.xml".format(fileNumber)),
            os.path.join(outputDirectory, "v{0}_nf.gdat".format(fileNumber)),
            runOptions,
            expect_success=True,
        )

    def _run_nfsim_rnf(self, xmlPath, outputPath, commands, runOptions=""):
        """Run an RNF script: the model and output file, then the commands
        of its execution block. runOptions, such as -seed, go on the command
        line."""
        runOptions = [x.strip() for x in runOptions.split(" ") if x.strip()]
        runOptions = withExtraRunOptions(runOptions)
        if os.path.exists(outputPath):
            os.remove(outputPath)
        rnfPath = outputPath + ".rnf"
        with open(rnfPath, "w") as rnf:
            rnf.write("-xml {0}\n-o {1}\nbegin\n".format(xmlPath, outputPath))
            rnf.write("\n".join(commands) + "\nend\n")
        with open(os.devnull, "w") as fnull:
            result = subprocess.run(
                [nfsimPath, "-rnf", rnfPath] + runOptions, stdout=fnull, stderr=fnull
            )
        self.assertEqual(result.returncode, 0, f"NFsim failed for RNF script on {xmlPath}")
        self.assertTrue(
            os.path.exists(outputPath),
            f"NFsim did not create expected output file for RNF script on {xmlPath}",
        )
        return self._load_gdat(outputPath)

    def _write_parameters(self, xmlPath, outputPath, values):
        """Copy a BioNetGen XML file with the given parameter values written in."""
        with open(xmlPath, "r") as source:
            xml = source.read()
        for name, value in values.items():
            xml, n = re.subn(
                r'(<Parameter id="{0}" type="Constant" value=")[^"]*(" expr=")[^"]*(")'.format(name),
                r"\g<1>{0}\g<2>{0}\g<3>".format(value),
                xml,
            )
            self.assertEqual(n, 1, f"parameter {name} not found in {xmlPath}")
        with open(outputPath, "w") as out:
            out.write(xml)
        return outputPath

    def _assert_same_seed_connectivity_parity(self, xmlPath, runOptions, label):
        with tempfile.TemporaryDirectory() as tmpdir:
            offPath = os.path.join(tmpdir, "off.gdat")
            onPath = os.path.join(tmpdir, "on.gdat")

            connectOptions = f"{runOptions} -connect".strip()
            # The reference run must stay without -connect even when
            # NFSIM_EXTRA_OPTIONS adds it to every other run.
            self._run_nfsim_xml(xmlPath, offPath, runOptions,
                                skipExtraOptions=("-connect",))
            self._run_nfsim_xml(xmlPath, onPath, connectOptions)

            offHeaders, offData = self._load_gdat(offPath)
            onHeaders, onData = self._load_gdat(onPath)

            self.assertEqual(
                offHeaders,
                onHeaders,
                f"Connectivity regression changed {label} output columns",
            )
            self.assertEqual(
                offData.shape,
                onData.shape,
                f"Connectivity regression changed {label} output shape",
            )
            self.assertTrue(
                np.array_equal(offData, onData),
                f"Connectivity regression changed the same-seed {label} trajectory",
            )

    def test_connectivity_preserves_seeded_tlbr_trajectory(self):
        self._assert_same_seed_connectivity_parity(
            os.path.join(nfsimPrePath, "test", "tlbr", "tlbr.xml"),
            "-sim 1 -oSteps 100 -seed 1",
            "TLBR",
        )

    def test_connectivity_preserves_seeded_local_function_trajectory(self):
        # testSuite/t3 exercises local-function membership updates on a much
        # smaller model than AN_chemotaxis while still reproducing the
        # master-vs-connect divergence fixed by this branch.
        self._assert_same_seed_connectivity_parity(
            os.path.join(nfsimPrePath, "test", "testSuite", "t3.xml"),
            "-sim 1 -oSteps 20 -seed 1",
            "testSuite t3",
        )

    def test_connectivity_preserves_seeded_synthesis_trajectory(self):
        # basicModels/v26 has a rule that creates a bound complex from nothing
        # (0 -> ribosome(asite!1).mrna(p0~blocked!1,...)). The new molecules
        # must reach the rules that match them, or -connect silently drops
        # every reaction downstream of the synthesis.
        self._bng_generate(mfolder, "26")
        self._assert_same_seed_connectivity_parity(
            os.path.join(mfolder, "v26.xml"),
            "-sim 100 -oSteps 100 -utl 3 -gml 1000000 -seed 5",
            "synthesis of a bound complex (v26)",
        )

    def _assert_regression_connectivity_parity(self, name, label, options="",
                                               simTime=5):
        self._assert_same_seed_connectivity_parity(
            os.path.join(nfsimPrePath, "validate", "regressions", name + ".xml"),
            f"-sim {simTime} -oSteps 50 -seed 7 {options}".strip(),
            label,
        )

    def test_connectivity_tracks_partner_of_deleted_molecule(self):
        # M() -> 0 DeleteMolecules frees Y(c) on a partner the rule never
        # maps; Y(c,s~U) -> Y(c,s~P) must see it.
        self._assert_regression_connectivity_parity(
            "issue107_connect_delete_partner", "DeleteMolecules partner")

    def test_connectivity_tracks_dot_pattern_after_split_of_unmapped(self):
        # Unbinding X-Y separates A from B; A(s~U).B() must drop A even
        # though neither A nor B is mapped by the unbinding rule.
        self._assert_regression_connectivity_parity(
            "issue107_connect_dot_split", "dot-joined pattern, unmapped")

    def test_connectivity_tracks_dot_pattern_after_split_of_mapped(self):
        # Same, with A mapped by the unbinding rule but sharing no component
        # with A(s~U).B(t~0).
        self._assert_regression_connectivity_parity(
            "issue107_connect_dot_direct", "dot-joined pattern, mapped")

    def test_connectivity_tracks_move_connected(self):
        # MoveConnected carries A, which the rule never maps, into EC.
        self._assert_regression_connectivity_parity(
            "issue107_connect_move_connected", "MoveConnected")

    def test_connectivity_tracks_per_complex_reactant_count(self):
        # With complex bookkeeping on (the Species observable turns it on),
        # B(t~1) in phos is counted once per complex, so binding B to S changes
        # phos's propensity although bind and phos share no component.
        self._assert_regression_connectivity_parity(
            "issue107_connect_complex_count", "per-complex reactant count")

    def test_connectivity_tracks_rulemonkey_same_complex_pairs(self):
        # Verify -connect parity under -cb -rm on unbinding/rebinding + bimolecular phosphorylation.
        self._assert_regression_connectivity_parity(
            "issue107_connect_rulemonkey", "RuleMonkey exact counting",
            "-cb -rm", simTime=20)

    def test_connectivity_tracks_rulemonkey_ring_opening(self):
        # Verify -connect parity under -rm on ring opening + split.
        self._assert_regression_connectivity_parity(
            "issue107_connect_rulemonkey_ring", "RuleMonkey ring opening",
            "-rm", simTime=10)

    def test_connectivity_tracks_kept_unbinding_without_checks(self):
        # cut keeps A and B in one product pattern only through ".", and with
        # -no-bscb nothing enforces that, so cut can split them and change
        # A(s~U).B(t~0).
        self._assert_regression_connectivity_parity(
            "issue107_connect_kept_unbinding", "unenforced kept unbinding",
            "-no-bscb", simTime=10)

    def test_connectivity_tracks_energy_pattern_reactions(self):
        # Energy-pattern reactions record no templates. Without a connection
        # the reverse of bindE keeps complexes offReg has split, and NFsim
        # stops with "Trying to unbind a binding site that is not bound".
        self._assert_regression_connectivity_parity(
            "issue107_connect_energy", "energy-pattern reactions")

    def test_connectivity_tracks_move_in_rule_that_deletes_species(self):
        # mv deletes A's species and moves X; the deletion must not stop the
        # connection check before it reaches the move.
        self._assert_regression_connectivity_parity(
            "issue107_connect_species_delete_move", "move with species deletion")

    def test_connectivity_tracks_dot_pattern_beyond_pattern_size(self):
        # A and B in A(s~U).B(t~0) sit six bonds apart. flipB changes B, and
        # A must be refreshed although no pattern is that long.
        self._assert_regression_connectivity_parity(
            "issue107_connect_far_dot", "dot pattern across a long chain")

    def test_connectivity_tracks_move_connected_beyond_pattern_size(self):
        # MoveConnected carries A, five bonds from the moved X, into EC.
        self._assert_regression_connectivity_parity(
            "issue107_connect_far_move", "MoveConnected across a long chain")

    def _final_value(self, name, column, runOptions):
        xmlPath = os.path.join(nfsimPrePath, "validate", "regressions", name + ".xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            outPath = os.path.join(tmpdir, "out.gdat")
            self._run_nfsim_xml(xmlPath, outPath, runOptions)
            headers, data = self._load_gdat(outPath)
        return data[-1, headers.index(column)]

    def test_default_traversal_limit_covers_dot_pattern(self):
        # With a limit taken from pattern sizes, A was never refreshed when B,
        # six bonds away, changed, and A(s~P) stayed near 0 instead of ~60.
        value = self._final_value(
            "issue107_far_dot", "AP", "-sim 20 -oSteps 10 -seed 7")
        self.assertGreater(value, 30, "A(s~U).B(t~0) missed changes to a distant B")

    def test_default_traversal_limit_covers_move_connected(self):
        # With a limit taken from pattern sizes, A was never refreshed after
        # MoveConnected carried it into EC, and A(s~P) stayed 0 instead of ~195.
        value = self._final_value(
            "issue107_far_move", "AP", "-sim 20 -oSteps 10 -seed 7")
        self.assertGreater(value, 100, "MoveConnected left a distant A out of date")

    def _assert_matching_output_schedules(
        self, xmlName, continuousOptions, chunkedOptions
    ):
        xmlPath = os.path.join(mfolder, xmlName)
        with tempfile.TemporaryDirectory(prefix="nfsim_step_to_") as tmpdir:
            continuousOutput = os.path.join(tmpdir, "continuous_nf.gdat")
            chunkedOutput = os.path.join(tmpdir, "chunked_nf.gdat")

            self._run_nfsim_xml(xmlPath, continuousOutput, continuousOptions)
            self._run_nfsim_xml(xmlPath, chunkedOutput, chunkedOptions)

            continuousHeaders, continuousData = self._load_gdat(continuousOutput)
            chunkedHeaders, chunkedData = self._load_gdat(chunkedOutput)

            self.assertEqual(
                chunkedHeaders,
                continuousHeaders,
                f"Chunked stepTo output headers differed from continuous run for {xmlName}",
            )
            self.assertEqual(
                chunkedData.shape,
                continuousData.shape,
                f"Chunked stepTo output shape differed from continuous run for {xmlName}",
            )
            if not np.array_equal(chunkedData, continuousData):
                diffIndex = np.argwhere(chunkedData != continuousData)[0]
                row = int(diffIndex[0])
                col = int(diffIndex[1])
                self.fail(
                    f"Chunked stepTo output diverged from continuous run for {xmlName} "
                    f"at time={continuousData[row, 0]} column={continuousHeaders[col]}: "
                    f"expected {continuousData[row, col]}, observed {chunkedData[row, col]}"
                )

    def test_issue48_ring_unbinding_requires_disconnection(self):
        outputDirectory = mfolder
        fileNumber = "37"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 20 -oSteps 20 -cb -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v37_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Issue #48 regression model produced no NFsim output"
        )

        try:
            bondsIdx = headers.index("Obs_Bonds")
            ringsIdx = headers.index("Obs_Rings")
        except ValueError:
            self.fail(
                "Issue #48 regression output missing Obs_Bonds or Obs_Rings columns"
            )

        # In a 4-bond ring, breaking any single bond does not disconnect the species,
        # so L(r!1).R(l!1) -> L(r)+R(l) must never fire.
        self.assertTrue(
            np.allclose(nf[:, bondsIdx], 4000.0),
            "Issue #48 failed: Obs_Bonds changed in ring-only system",
        )
        self.assertTrue(
            np.allclose(nf[:, ringsIdx], 1000.0),
            "Issue #48 failed: Obs_Rings changed in ring-only system",
        )

    def test_issue49_species_observable_auto_enable_no_crash(self):
        outputDirectory = mfolder
        fileNumber = "38"

        self._bng_generate(outputDirectory, fileNumber)

        # Run with -no-bscb to exercise auto-enable path for Species observables:
        # complex bookkeeping is otherwise on by default.
        self._run_nfsim(
            outputDirectory, fileNumber, "-sim 10 -oSteps 10 -seed 2 -no-bscb"
        )

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v38_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Issue #49 regression model produced no NFsim output"
        )
        self.assertTrue(
            np.isfinite(nf).all(),
            "Issue #49 failed: NFsim output contains non-finite values",
        )

        # Basic sanity: output includes Species observable column and values are non-negative.
        self.assertIn(
            "Obs_Dimer", headers, "Issue #49 regression output missing Obs_Dimer column"
        )
        dimerIdx = headers.index("Obs_Dimer")
        self.assertTrue(
            np.all(nf[:, dimerIdx] >= 0),
            "Issue #49 failed: Obs_Dimer has negative values",
        )

    def test_internal_bond_reconnection_runs_with_complex_bookkeeping(self):
        # basicModels/v31 breaks a molecule's internal bond and reconnects one end
        # to another molecule, which can leave a picked MappingSet with an unmapped
        # entry. ReactionClass::fire treats that as a null event, but it used to do
        # so only after checkMolecularity had run, and with complex bookkeeping on
        # that check reads the complex of the unmapped molecule. The model ran with
        # no flags and segfaulted with -cb or -bscb.
        outputDirectory = mfolder
        fileNumber = "31"

        self._bng_generate(outputDirectory, fileNumber)
        for flag in ("-cb", "-bscb"):
            self._run_nfsim(
                outputDirectory,
                fileNumber,
                "-sim 1 -oSteps 1 -seed 1 {0}".format(flag),
            )

    def test_issue53_default_gml_uses_large_limit(self):
        outputDirectory = mfolder
        fileNumber = "36"

        self._bng_generate(outputDirectory, fileNumber)

        # Run without -gml to verify default has been raised and very large populations are supported.
        self._run_nfsim(outputDirectory, fileNumber, "-sim 1 -oSteps 1 -seed 123")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v36_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Issue #53 regression model produced no NFsim output"
        )
        self.assertIn(
            "A", headers, "Issue #53 regression output missing molecule count column A"
        )
        aIdx = headers.index("A")
        self.assertEqual(
            nf[-1, aIdx],
            250001.0,
            "Issue #53 failed: expected 250001 molecules after initialization",
        )

    def test_issue52_auto_utl_for_multi_molecule_unimolecular_patterns(self):
        outputDirectory = mfolder
        fileNumber = "33"

        self._bng_generate(outputDirectory, fileNumber)

        # Run with default UTL auto (no -utl) to verify the +1 auto-corrected limit holds.
        self._run_nfsim(
            outputDirectory, fileNumber, "-sim 40000 -oSteps 800 -cb -seed 1"
        )

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v33_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Issue #52 regression model produced no NFsim output"
        )
        self.assertIn(
            "AC", headers, "Issue #52 regression output missing AC observable"
        )
        acIdx = headers.index("AC")
        # Basic sanity: final AC count should be finite and non-negative.
        self.assertTrue(
            np.isfinite(nf[-1, acIdx]), "Issue #52 failed: final AC is not finite"
        )

    def test_sim_does_not_fire_past_its_end_time(self):
        # Issue #145. System::sim fired the reaction drawn past its end time and
        # left the clock there: -ss saved that reaction, and the next RNF sim
        # started from its time. The total propensity here is 0.1, so the first
        # waiting time is about 10 and a run of 1 fires nothing.
        fixtureDir = os.path.join(nfsimPrePath, "test", "Issue145")
        xmlPath = os.path.abspath(os.path.join(fixtureDir, "issue145_slow.xml"))
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                speciesPath = os.path.join(tmpdir, "end_{0}.species".format(seed))
                self._run_nfsim_xml(
                    xmlPath,
                    os.path.join(tmpdir, "end_{0}.gdat".format(seed)),
                    "-sim 1 -oSteps 1 -seed {0} -ss {1}".format(seed, speciesPath),
                )
                with open(speciesPath) as f:
                    species = [l.split() for l in f if l.strip() and not l.startswith("#")]
                self.assertEqual(
                    species,
                    [["A(s~0)", "1000"]],
                    "Issue #145: -ss saved a reaction fired past the end of the run",
                )

                rnfPath = os.path.join(tmpdir, "two_sims_{0}.rnf".format(seed))
                gdatPath = os.path.join(tmpdir, "two_sims_{0}.gdat".format(seed))
                with open(rnfPath, "w") as f:
                    f.write("-xml {0}\n-o {1}\nbegin\nsim 1 1\nsim 1 2\nend\n".format(xmlPath, gdatPath))
                with open(os.devnull, "w") as fnull:
                    result = subprocess.run(
                        [nfsimPath, "-rnf", rnfPath, "-seed", str(seed)],
                        stdout=fnull,
                        stderr=fnull,
                    )
                self.assertEqual(result.returncode, 0, "NFsim failed on the issue #145 RNF script")
                headers, data = self._load_gdat(gdatPath)
                self.assertTrue(
                    np.allclose(data[:, 0], [0.0, 1.0, 1.0, 1.5, 2.0]),
                    "Issue #145: the second sim did not start where the first ended: {0}".format(data[:, 0]),
                )
                self.assertEqual(
                    data[2, headers.index("A1")],
                    0.0,
                    "Issue #145: a reaction fired between the two sims",
                )

    def test_step_to_chunking_matches_continuous_run(self):
        self._assert_matching_output_schedules(
            "step_to_cache.xml",
            "-sim 10 -oSteps 10 -seed 1",
            "-sim 10 -oTimes 0,1,2,3,4,5,6,7,8,9,10 -seed 1",
        )

    def test_step_to_zero_propensity_matches_continuous_run(self):
        self._assert_matching_output_schedules(
            "step_to_zero_propensity.xml",
            "-sim 2 -oSteps 2 -seed 1",
            "-sim 2 -oTimes 0,1,2 -seed 1",
        )

    def test_rnf_set_reaches_a_rule_whose_rate_is_zero_at_load(self):
        # A rule whose base rate was zero at load was left out of the System,
        # so "set kon 3" and "update" in an RNF script changed the parameter
        # and no rule read it. BioNetGen writes every rate as a parameter (a
        # literal 0 becomes _rateLaw1 = 0), so any of them can be set later.
        fixtureDir = os.path.join(nfsimPrePath, "test", "setParameter")
        seeds = range(1, 11)
        with tempfile.TemporaryDirectory() as tmpdir:
            outputPath = os.path.join(tmpdir, "zero.gdat")

            # kon set to 3 after one time unit (koff = 1, 1000 A): one time
            # unit later the mean A1 is 750*(1 - exp(-4)) = 736.3. The standard
            # error of a 10-seed mean is about 5; with the rule left out, A1 is 0.
            # Nothing can fire before the switch, so the first sim ends at t = 1
            # exactly and the second at t = 2.
            xmlPath = os.path.join(fixtureDir, "zero_rate_rule.xml")
            commands = ["sim 1 1", "set kon 3", "update", "sim 1 1"]
            finals = []
            for seed in seeds:
                headers, data = self._run_nfsim_rnf(
                    xmlPath, outputPath, commands, "-seed {0}".format(seed)
                )
                self.assertEqual(data[-1, headers.index("time")], 2.0)
                finals.append(data[-1, headers.index("A1")])
            self.assertAlmostEqual(
                np.mean(finals),
                736.3,
                delta=40.0,
                msg="a rule whose rate was 0 at load did not follow 'set kon 3'",
            )

            # A symmetric binding rule, switched on the same way: the new rate
            # must carry the rule's symmetry factor (0.5). A network SSA gives
            # AA = 100.3 +/- 0.6 five time units after the switch, and about
            # 124 without the factor. The standard error of a 10-seed mean is
            # about 2.5. Again nothing fires before the switch.
            xmlPath = os.path.join(fixtureDir, "zero_rate_dimer.xml")
            commands = ["sim 1 1", "set kf 0.01", "update", "sim 5 5"]
            finals = []
            for seed in seeds:
                headers, data = self._run_nfsim_rnf(
                    xmlPath, outputPath, commands, "-seed {0}".format(seed)
                )
                self.assertEqual(data[-1, headers.index("time")], 6.0)
                finals.append(data[-1, headers.index("AA")])
            self.assertAlmostEqual(
                np.mean(finals),
                100.3,
                delta=12.0,
                msg="a symmetric rule whose rate was 0 at load did not follow 'set kf 0.01'",
            )

            # A set before the first sim gives, seed for seed, the trajectory
            # of the model with the value written into the XML.
            for name, values, simCommand, runOptions in (
                ("zero_rate_rule", {"kon": "3"}, "sim 2 4", "-sim 2 -oSteps 4"),
                ("zero_rate_dimer", {"kf": "0.01"}, "sim 5 5", "-sim 5 -oSteps 5"),
            ):
                xmlPath = os.path.join(fixtureDir, name + ".xml")
                writtenPath = self._write_parameters(
                    xmlPath, os.path.join(tmpdir, name + "_written.xml"), values
                )
                commands = ["set {0} {1}".format(*item) for item in values.items()]
                commands += ["update", simCommand]
                for seed in range(1, 4):
                    _, scripted = self._run_nfsim_rnf(
                        xmlPath, outputPath, commands, "-seed {0}".format(seed)
                    )
                    writtenOutput = os.path.join(tmpdir, name + "_written.gdat")
                    self._run_nfsim_xml(
                        writtenPath, writtenOutput, "{0} -seed {1}".format(runOptions, seed)
                    )
                    _, written = self._load_gdat(writtenOutput)
                    self.assertTrue(
                        np.array_equal(scripted, written),
                        f"{name}, seed {seed}: a set before the first sim did not give "
                        "the run with the value written into the XML",
                    )

    def test_rnf_command_is_its_first_word(self):
        # Issue #144. RNF commands were told apart by substring, in the order
        # echo, print, eq, sim, ..., set, so "set Keq 5" ran as "eq 5": it
        # equilibrated for 5 time units and left Keq at 1. A set must give the
        # run of the model with the value written into the XML.
        xmlPath = os.path.join(nfsimPrePath, "test", "Issue144", "issue144_keq.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            written = self._write_parameters(
                xmlPath, os.path.join(tmpdir, "keq5.xml"), {"Keq": 5}
            )
            for seed in (1, 2, 3):
                headers, data = self._run_nfsim_rnf(
                    xmlPath,
                    os.path.join(tmpdir, "set_{0}.gdat".format(seed)),
                    ["set Keq 5", "update", "sim 0.1 2"],
                    "-seed {0}".format(seed),
                )
                self.assertEqual(
                    data[0, headers.index("A1")],
                    0.0,
                    "Issue #144: 'set Keq 5' ran something before the sim",
                )
                refHeaders, ref = self._run_nfsim_rnf(
                    written,
                    os.path.join(tmpdir, "ref_{0}.gdat".format(seed)),
                    ["sim 0.1 2"],
                    "-seed {0}".format(seed),
                )
                self.assertTrue(
                    np.array_equal(data, ref),
                    "Issue #144: 'set Keq 5' did not give the run with Keq = 5",
                )

    def test_mm_rate_law_survives_small_km_with_enzyme_in_excess(self):
        # BioNetGen issue 323. The free substrate of the MM rate law used to be
        # computed as 0.5*(b + sqrt(b*b + 4*Km*S)) with b = S - Km - E. That form
        # cancels catastrophically for b < 0 and rounds to exactly zero once
        # 4*Km*S drops below about 1e-16*b*b, leaving a propensity of zero and a
        # reaction that never fires. With Km << E - S the free substrate is
        # Km*S/(E-S) and the propensity reduces to kcat*S, so the substrate decays
        # as a first order death process: P(t) = S0*(1 - exp(-kcat*t)).
        xmlPath = os.path.join(nfsimPrePath, "test", "MM", "mm_small_km.xml")
        S0, kcat, nSeeds = 100.0, 1.0, 20

        total = None
        headers = None
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in range(1, nSeeds + 1):
                outPath = os.path.join(tmpdir, "mm_{0}.gdat".format(seed))
                self._run_nfsim_xml(xmlPath, outPath, "-sim 4 -oSteps 4 -seed {0}".format(seed))
                headers, data = self._load_gdat(outPath)
                total = data if total is None else total + data
        mean = total / nSeeds

        times = mean[:, headers.index("time")]
        meanP = mean[:, headers.index("Pn")]
        expected = S0 * (1.0 - np.exp(-kcat * times))

        # The reaction fired at all. On the old expression every seed returns a
        # flat zero trajectory, so this alone catches the regression.
        self.assertTrue(
            meanP[-1] > 0.0,
            "MM rate law never fired for small Km with the enzyme in excess",
        )
        # Well clear of the stochastic spread: at t=1 the standard error of the
        # mean over 20 seeds is about 1.7% of the expected value.
        for t, got, want in zip(times[1:], meanP[1:], expected[1:]):
            self.assertAlmostEqual(
                got / want,
                1.0,
                delta=0.15,
                msg="MM product at t={0} averaged {1} over {2} seeds, expected about {3}".format(
                    t, got, nSeeds, want
                ),
            )

    def _mean_final_row(self, xmlPath, runOptions, nSeeds):
        """Mean of the final output row over seeds 1..nSeeds. Returns (headers, row)."""
        total = None
        headers = None
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in range(1, nSeeds + 1):
                outPath = os.path.join(tmpdir, "run_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "{0} -seed {1}".format(runOptions, seed)
                )
                headers, data = self._load_gdat(outPath)
                total = data if total is None else total + data
        return headers, (total / nSeeds)[-1]

    def test_cb_enforces_same_complex_reactant_molecularity(self):
        # Issue #51. The XML runner routes BioNetGen's complex=>1 / -cb policy
        # into the same distinct-complex molecularity guard as -bscb, and that
        # guard is on by default. A and B below are already in one complex, so
        # their free x/y sites must remain unreacted with no flag and under
        # either complex flag, and may bind only once -no-bscb turns the guard
        # off.
        xmlPath = os.path.join(nfsimPrePath, "test", "Issue51", "issue51.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            finalCounts = {}
            for label, options in [
                ("none", ""),
                ("cb", "-cb"),
                ("bscb", "-bscb"),
                ("nobscb", "-no-bscb"),
            ]:
                outputPath = os.path.join(tmpdir, "{0}.gdat".format(label))
                self._run_nfsim_xml(
                    xmlPath,
                    outputPath,
                    "-sim 1 -oSteps 1 -seed 1 {0}".format(options),
                )
                headers, data = self._load_gdat(outputPath)
                finalCounts[label] = data[-1, headers.index("bound")]

        self.assertEqual(
            finalCounts["nobscb"],
            1.0,
            "Issue #51 fixture no longer demonstrates same-complex binding",
        )
        self.assertEqual(
            finalCounts["none"],
            0.0,
            "Issue #51 failed: distinct reactant complexes are not enforced by default",
        )
        self.assertEqual(
            finalCounts["cb"],
            0.0,
            "Issue #51 failed: -cb did not enforce distinct reactant complexes",
        )
        self.assertEqual(
            finalCounts["bscb"],
            0.0,
            "Issue #51 failed: -bscb allowed a same-complex reactant match",
        )

    def test_absolute_start_time_offsets_time_functions_and_output(self):
        # Issue #78. The CLI accepted no usable absolute start time: output was
        # still zero-based, and generic BioNetGen time() expressions were not
        # bound to the simulator clock. Explicit output times exercise both the
        # time axis and function value at the requested sample times.
        xmlPath = os.path.join(nfsimPrePath, "test", "Issue78", "issue78.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            outputPath = os.path.join(tmpdir, "issue78.gdat")
            self._run_nfsim_xml(
                xmlPath,
                outputPath,
                "-i 100 -sim 2 -oTimes 0,1,2 -ogf -seed 1",
            )
            headers, data = self._load_gdat(outputPath)

        timeIdx = headers.index("time")
        stimulusIdx = headers.index("stimulus()")
        xIdx = headers.index("Xtot")
        self.assertTrue(
            np.allclose(data[:, timeIdx], [100.0, 101.0, 102.0]),
            "Issue #78 failed: output time axis did not include the absolute start time",
        )
        self.assertTrue(
            np.allclose(data[:, stimulusIdx], data[:, timeIdx]),
            "Issue #78 failed: generic time() function did not follow the simulator clock",
        )
        self.assertTrue(
            np.all(np.diff(data[:, xIdx]) >= 0.0),
            "Issue #78 fixture produced decreasing zero-order product counts",
        )

    def test_rate_law_that_reads_time_is_refused(self):
        # Issue #112. NFsim keeps each waiting time drawn at the last event, so a
        # rate that reads time() was re-read only when a reaction fired: a rate
        # that starts at zero never fired. Until that is fixed, a rate law that
        # reads time(), directly or through another function, is refused at
        # load, and a time() function that is only output still runs.
        fixtureDir = os.path.join(nfsimPrePath, "test", "Issue112")
        with tempfile.TemporaryDirectory() as tmpdir:
            for name in ("issue112_direct", "issue112_nested"):
                self._run_nfsim_xml(
                    os.path.join(fixtureDir, name + ".xml"),
                    os.path.join(tmpdir, name + ".gdat"),
                    "-sim 10 -oSteps 2 -seed 1",
                    expect_success=False,
                )
            outputPath = os.path.join(tmpdir, "issue112_output_only.gdat")
            self._run_nfsim_xml(
                os.path.join(fixtureDir, "issue112_output_only.xml"),
                outputPath,
                "-sim 10 -oSteps 2 -ogf -seed 1",
            )
            headers, data = self._load_gdat(outputPath)
        self.assertTrue(
            np.allclose(data[:, headers.index("clock()")], data[:, headers.index("time")]),
            "Issue #112: an output-only time() function did not follow the clock",
        )
        self.assertLess(
            data[-1, headers.index("A0")],
            100.0,
            "Issue #112: the constant-rate rule beside an output-only time() function never fired",
        )

    def test_rate_law_that_reads_a_table_of_time_follows_it(self):
        # Issue #142. A table function indexed by time changes its value at
        # its breakpoints, and a linear one between them, whether or not a
        # reaction fires. NFsim read it only when a reaction fired, so a rate
        # that is 0 until a breakpoint never turned on, and a step took effect
        # one waiting time late. Each A leaves on its own, so the mean of A0 is
        # N*exp(-F(t)), F the integral of the rate. Both -oSteps (System::sim)
        # and -oTimes (System::stepTo) are checked against it, at 40 seeds,
        # within 4 standard errors.
        fixtureDir = os.path.join(nfsimPrePath, "test", "Issue142")
        N, nSeeds = 1000.0, 40
        times = [0.5 * i for i in range(9)]

        def ramp(t):
            return t * t / 4.0 if t <= 2 else 1.0 + (t - 2.0)

        integrated = {
            "time_table_step": lambda t: 0.0 if t < 2 else 0.5 * (t - 2.0),
            "time_table_step_up": lambda t: 0.001 * t if t < 2 else 0.002 + (t - 2.0),
            "time_table_ramp": ramp,
        }
        oTimes = ",".join(repr(t) for t in times)
        with tempfile.TemporaryDirectory() as tmpdir:
            for name, F in integrated.items():
                for path in ("-oSteps 8", "-oTimes " + oTimes):
                    runs = []
                    for seed in range(1, nSeeds + 1):
                        outputPath = os.path.join(tmpdir, "{0}_{1}.gdat".format(name, seed))
                        self._run_nfsim_xml(
                            os.path.join(fixtureDir, name + ".xml"),
                            outputPath,
                            "-sim 4 {0} -seed {1}".format(path, seed),
                        )
                        headers, data = self._load_gdat(outputPath)
                        self.assertTrue(np.allclose(data[:, headers.index("time")], times))
                        runs.append(data[:, headers.index("A0")])
                    mean = np.mean(runs, axis=0)
                    for t, m in zip(times, mean):
                        p = np.exp(-F(t))
                        sem = np.sqrt(N * p * (1.0 - p) / nSeeds)
                        self.assertLessEqual(
                            abs(m - N * p),
                            4.0 * sem + 0.5,
                            "Issue #142: {0} ({1}) at t = {2}: mean A0 {3:.1f}, exact {4:.1f}".format(
                                name, path.split()[0], t, m, N * p
                            ),
                        )
            # A rate law with an argument keeps its value for each reactant
            # until that reactant changes, so it would not follow the table:
            # it is refused at load.
            self._run_nfsim_xml(
                os.path.join(fixtureDir, "time_table_local.xml"),
                os.path.join(tmpdir, "time_table_local.gdat"),
                "-sim 4 -oSteps 8 -seed 1",
                expect_success=False,
            )

    def test_species_observable_function_dependency_updates_after_events(self):
        # Issue #86. Species observable counts were changed through the bulk
        # straightAdd/straightSubtract path during events, so functional rates
        # depending on them stayed at their initial value until output rebuilt
        # the count. The paired production reactions must therefore agree when
        # one uses the Species count and the other uses the molecule count.
        xmlPath = os.path.join(nfsimPrePath, "test", "Issue86", "issue86.xml")
        headers, mean = self._mean_final_row(
            xmlPath, "-sim 300 -oSteps 1 -cb", 5
        )

        self.assertAlmostEqual(
            mean[headers.index("Sobs")],
            mean[headers.index("Mobs")],
            delta=1e-6,
            msg="Issue #86 fixture's Species and molecule observables diverged",
        )
        speciesProduct = mean[headers.index("Ps_n")]
        moleculeProduct = mean[headers.index("Pm_n")]
        self.assertGreater(moleculeProduct, 0.0)
        self.assertLess(
            speciesProduct / moleculeProduct,
            1.5,
            "Issue #86 failed: Species-observable-dependent production stayed stale",
        )
        self.assertLess(
            abs(speciesProduct - moleculeProduct),
            1000.0,
            "Issue #86 failed: Species-observable-dependent rate did not refresh",
        )

    def _run_reactant_count_fixture(self, tmpdir, xmlPath):
        name = os.path.splitext(os.path.basename(xmlPath))[0]
        outputPath = os.path.join(tmpdir, name + ".gdat")
        result = subprocess.run(
            [nfsimPath, "-xml", xmlPath, "-o", outputPath, "-sim", "1", "-oSteps", "2",
             "-seed", "1"] + withExtraRunOptions([]),
            capture_output=True, text=True, timeout=60,
        )
        return result, outputPath, result.stdout + result.stderr

    def test_rate_law_reading_a_reactant_the_rule_lacks_is_refused(self):
        # A rate law that reads reactant_N() reads the count of the rule's Nth
        # reactant. A zero-order rule has none, and its rate law was evaluated
        # with no counts at all: the run crashed (exit 139). A rule with fewer
        # than N reactants read past the counts it had, with a global rate law,
        # a local one, and a FunctionProduct. Each is refused at load, by name,
        # without a crash, and NFsim exits 1 (#170).
        fixtureDir = os.path.join(nfsimPrePath, "test", "ReactantCount")
        with tempfile.TemporaryDirectory() as tmpdir:
            for name, n in (("reactant_count_zero_order", 1),
                            ("reactant_count_unimolecular", 2),
                            ("reactant_count_local", 2),
                            ("reactant_count_product", 3)):
                with self.subTest(name=name):
                    result, outputPath, text = self._run_reactant_count_fixture(
                        tmpdir, os.path.join(fixtureDir, name + ".xml")
                    )
                    self.assertEqual(result.returncode, 1, "NFsim crashed or exited 0\n" + text[-2000:])
                    self.assertFalse(os.path.exists(outputPath), "NFsim ran the rule")
                    self.assertIn("which reads reactant_{0}()".format(n), text, text[-2000:])

    def test_rate_law_reading_reactants_the_rule_has_is_accepted(self):
        # The refusal above must not reach a rule with as many reactants as its
        # rate law reads (a bimolecular rule reading reactant_2(), and the
        # FunctionProduct fixture reading reactant_2() in place of reactant_3()),
        # nor a name that only contains reactant_N, such as kreactant_2.
        fixtureDir = os.path.join(nfsimPrePath, "test", "ReactantCount")
        with tempfile.TemporaryDirectory() as tmpdir:
            productPath = os.path.join(tmpdir, "reactant_count_product_ok.xml")
            with open(os.path.join(fixtureDir, "reactant_count_product.xml"), "r") as f:
                xml = f.read()
            self.assertIn("reactant_3", xml)
            with open(productPath, "w") as f:
                f.write(xml.replace("reactant_3", "reactant_2"))
            for xmlPath in (os.path.join(fixtureDir, "reactant_count_accepted.xml"), productPath):
                with self.subTest(xml=os.path.basename(xmlPath)):
                    result, outputPath, text = self._run_reactant_count_fixture(tmpdir, xmlPath)
                    self.assertEqual(result.returncode, 0, text[-2000:])
                    self.assertTrue(os.path.exists(outputPath), text[-2000:])
                    self.assertNotIn("which reads reactant_", text)
                    self.assertNotIn("Not given enough reactants", text)

    def test_totalrate_is_rejected_for_unsupported_rate_laws(self):
        # Issue #91. These rate-law implementations have no TotalRate
        # semantics. They must fail explicitly instead of silently running the
        # per-instance interpretation.
        cases = [
            (
                os.path.join(nfsimPrePath, "test", "MM", "mm_small_km.xml"),
                '<RateLaw id="RR1_RateLaw" type="MM" totalrate="0">',
                '<RateLaw id="RR1_RateLaw" type="MM" totalrate="1">',
                "TotalRate keyword is not compatible with MM",
            ),
            (
                os.path.join(nfsimPrePath, "test", "testSuite", "t3.xml"),
                '<RateLaw id="RR9_RateLaw" type="Function" name="_rateLaw1" totalrate="0">',
                '<RateLaw id="RR9_RateLaw" type="Function" name="_rateLaw1" totalrate="1">',
                "TotalRate keyword is not compatible with local functions",
            ),
        ]

        for xmlPath, sourceText, replacement, errorText in cases:
            with tempfile.TemporaryDirectory() as tmpdir:
                invalidPath = os.path.join(tmpdir, "invalid.xml")
                outputPath = os.path.join(tmpdir, "invalid.gdat")
                with open(xmlPath, "r") as source:
                    xml = source.read()
                self.assertIn(sourceText, xml, "TotalRate fixture no longer matches source XML")
                with open(invalidPath, "w") as invalid:
                    invalid.write(xml.replace(sourceText, replacement, 1))

                result = subprocess.run(
                    [nfsimPath, "-xml", invalidPath, "-o", outputPath, "-sim", "1"],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    universal_newlines=True,
                )

                self.assertTrue(
                    result.returncode != 0 or not os.path.exists(outputPath),
                    "unsupported TotalRate input unexpectedly produced a trajectory",
                )
                self.assertIn(
                    errorText,
                    result.stdout + result.stderr,
                    "unsupported TotalRate input did not report a clear error",
                )

    def test_unimplemented_rate_law_is_refused(self):
        # Issue #134. A rate law type NFsim does not implement (Hill) used to
        # print "Quitting." and then run the model without the rule. It is now
        # refused at load, so no output is written.
        xmlPath = os.path.join(nfsimPrePath, "test", "Issue134", "issue134_hill.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            outputPath = os.path.join(tmpdir, "issue134_hill.gdat")
            self._run_nfsim_xml(
                xmlPath, outputPath, "-sim 10 -oSteps 2 -seed 1", expect_success=False
            )
            self.assertFalse(
                os.path.exists(outputPath),
                "Issue #134: NFsim ran a model whose Hill rate law it cannot interpret",
            )

    def test_symmetry_factor_is_applied_on_every_rate_law(self):
        # ReactionClass's constructor scaled its own baseRate *argument*, which the
        # member had already been copied out of, so the symmetry correction was
        # computed and discarded. Only Ele recovered it, via setBaseRate(). Every
        # other rate law is built with baseRate=1 and never calls setBaseRate, so a
        # rule whose reactant pattern has a non-trivial automorphism ran at
        # 1/symmetry_factor times its intended rate -- 2x for a homodimer.
        #
        # Five dimer pools of X0 copies decay under five rate laws that all encode
        # the same intended per-dimer rate mu, so one expected value covers them
        # all: X0*exp(-mu*t) = 4000*exp(-1) = 1471.5. A dropped factor gives
        # 4000*exp(-2) = 541.3 instead, which is nowhere near it.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "symmetry", "symmetry_factor_rate_laws.xml"
        )
        headers, mean = self._mean_final_row(xmlPath, "-sim 1000 -oSteps 2 -cb", 5)

        expected = 4000.0 * np.exp(-1.0)
        # Per-seed scatter is ~30 counts, so a 5-seed mean has sigma ~13. A +/-170
        # band is ~13 sigma wide and still leaves the dropped-factor value 930
        # counts outside it.
        tolerance = 170.0

        pools = [
            ("Sym_fn", "symmetric, global function (FunctionalRxnClass)"),
            ("Sym_dor", "symmetric, local function (DORRxnClass)"),
            ("Sym_mm", "symmetric, Michaelis-Menten (MMRxnClass)"),
            # These three were already correct; they guard against applying the
            # factor twice, or applying it to an asymmetric rule.
            ("Sym_k", "symmetric, constant rate (BasicRxnClass, control)"),
            ("Asym_fn", "asymmetric, global function (control)"),
            ("Asym_mm", "asymmetric, Michaelis-Menten (control)"),
        ]
        for name, description in pools:
            got = mean[headers.index(name)]
            self.assertAlmostEqual(
                got,
                expected,
                delta=tolerance,
                msg="{0} ({1}) ended at {2:.1f}, expected about {3:.1f}; "
                "{4:.1f} means the symmetry factor was dropped".format(
                    name, description, got, expected, 4000.0 * np.exp(-2.0)
                ),
            )

        # The sharpest form of the claim, needing no expected value at all: a
        # rule's decay must not depend on whether its reactant pattern happens
        # to be symmetric.
        for symName, asymName, rateLaw in [
            ("Sym_fn", "Asym_fn", "global function"),
            ("Sym_mm", "Asym_mm", "Michaelis-Menten"),
        ]:
            sym = mean[headers.index(symName)]
            asym = mean[headers.index(asymName)]
            self.assertAlmostEqual(
                sym,
                asym,
                delta=2 * tolerance,
                msg="{0}: symmetric pool ended at {1:.1f}, asymmetric at {2:.1f}".format(
                    rateLaw, sym, asym
                ),
            )

    def test_totalrate_rules_are_not_scaled_by_the_symmetry_factor(self):
        # FunctionalRxnClass::update_a() scales the propensity by baseRate, which
        # for that class is the reaction center symmetry factor and nothing else.
        # It applied it whether or not the rule uses TotalRate, so a TotalRate
        # rule with a symmetric reaction center ran at a fraction of the rate the
        # model asks for, one half on a homodimer.
        #
        # TotalRate means the rate law gives the whole propensity of the rule. The
        # symmetry factor corrects a match count, and under TotalRate there is no
        # count to correct, so the factor must not be applied.
        #
        # Every BNG-generated TotalRate rule reaches this class and no other.
        # BNG2.pl forces a TotalRate rate law into a Function even when it is a
        # bare constant, which routes it past the Ele/setBaseRate() path, and it
        # rejects TotalRate on Sat/MM/Hill, on Arrhenius, and on local functions.
        #
        # Under TotalRate the propensity is constant while both reactant lists are
        # non-empty, so consumption is linear in time and the expected survivor
        # count is closed form. Both pools are built to land on the same one:
        # Tsym fires kt*T times consuming two A each, Tasym fires 2*kt*T times
        # consuming one B each, so both leave X0 - 2*kt*T = 4000 - 2000 = 2000.
        # A wrongly applied 0.5 halves Tsym's propensity and leaves 3000 instead.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "symmetry", "symmetry_factor_total_rate.xml"
        )
        headers, mean = self._mean_final_row(xmlPath, "-sim 1000 -oSteps 2", 5)

        expected = 2000.0
        halved = 3000.0
        # Firing counts are Poisson, so the symmetric pool's per-seed scatter is
        # 2*sqrt(1000) ~= 63 counts and a 5-seed mean has sigma ~= 28. A +/-200
        # band is ~7 sigma wide and still leaves the halved value 800 counts
        # outside it.
        tolerance = 200.0

        pools = [
            ("Tsym_free", "symmetric reaction center, TotalRate"),
            # symmetry_factor is 1 here, so no placement of the factor can move
            # this pool. It fails only if TotalRate handling broke some other way.
            ("Tasym_free", "asymmetric reaction center, TotalRate (control)"),
        ]
        for name, description in pools:
            got = mean[headers.index(name)]
            self.assertAlmostEqual(
                got,
                expected,
                delta=tolerance,
                msg="{0} ({1}) ended at {2:.1f}, expected about {3:.1f}; "
                "{4:.1f} means the symmetry factor was applied to a rule that "
                "states its own total rate".format(
                    name, description, got, expected, halved
                ),
            )

        # The sharpest form of the claim, needing no expected value at all: under
        # TotalRate a rule's propensity is whatever it says it is, so it must not
        # depend on whether its reactant pattern happens to be symmetric.
        sym = mean[headers.index("Tsym_free")]
        asym = mean[headers.index("Tasym_free")]
        self.assertAlmostEqual(
            sym,
            asym,
            delta=2 * tolerance,
            msg="TotalRate: symmetric pool ended at {0:.1f}, asymmetric at "
            "{1:.1f}".format(sym, asym),
        )

    def test_michaelis_menten_symmetry_factor_scales_the_substrate_count(self):
        # Where the MM law is linear in the substrate match count, scaling that
        # count and scaling the finished propensity coincide, so the fixture above
        # cannot tell them apart. This one sits at X0/Km = 0.4, where they
        # separate. The two rules differ only in whether the substrate dimer's
        # halves are the same molecule type, so they must decay together; there is
        # no closed form here and the pairing is the oracle.
        #
        # Measured over 10 seeds at t=2000:
        #     no factor at all              sym 164.4   asym 761.2
        #     factor on the propensity      sym 993.9   asym 751.8
        #     factor on the substrate count sym 758.0   asym 756.3
        xmlPath = os.path.join(
            nfsimPrePath, "test", "symmetry", "symmetry_factor_mm_saturated.xml"
        )
        headers, mean = self._mean_final_row(xmlPath, "-sim 2000 -oSteps 2 -cb", 10)

        sym = mean[headers.index("Sym_mm")]
        asym = mean[headers.index("Asym_mm")]
        # Per-seed scatter is ~25 counts, so a 10-seed mean has sigma ~8. An
        # 80-count band is ~10 sigma wide and leaves the propensity placement's
        # ~240 gap far outside.
        self.assertAlmostEqual(
            sym,
            asym,
            delta=80.0,
            msg="saturated MM: symmetric ended at {0:.1f}, asymmetric at {1:.1f}. A "
            "gap near +240 means the factor is being applied to the finished "
            "propensity instead of to the substrate count".format(sym, asym),
        )
        # Guard the fixture itself: if a parameter edit drifted this model back
        # into the linear regime the assertion above would keep passing while
        # having stopped discriminating. Linear-regime decay leaves ~1471.
        self.assertLess(
            asym,
            1100.0,
            "the MM control ended at {0:.1f}, too close to the linear-regime value "
            "-- this fixture no longer probes the nonlinear range".format(asym),
        )

    def test_rnf_set_reaches_michaelis_menten_kcat_and_km(self):
        # MMRxnClass held kcat and Km as the numbers read at load, so "set
        # kcat" and "set Km" with "update" in an RNF script changed the
        # parameters and left the rule running at its old kcat and Km.
        fixturePath = os.path.join(nfsimPrePath, "test", "setParameter", "mm_set_parameter.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            outputPath = os.path.join(tmpdir, "mm.gdat")

            # kcat 1 -> 4 and Km 1000 -> 100 after one time unit. Three time
            # units later a network SSA gives Ptot = 542.5 +/- 1.5; the old
            # kcat and Km give about 96. The standard error of a 10-seed mean
            # is about 7.
            commands = ["sim 1 1", "set kcat 4", "set Km 100", "update", "sim 3 3"]
            finals = []
            for seed in range(1, 11):
                headers, data = self._run_nfsim_rnf(
                    fixturePath, outputPath, commands, "-seed {0}".format(seed)
                )
                finals.append(data[-1, headers.index("Ptot")])
            self.assertAlmostEqual(
                np.mean(finals),
                542.5,
                delta=50.0,
                msg="a Michaelis-Menten rule did not follow 'set kcat 4' and 'set Km 100'",
            )

            # A set before the first sim gives, seed for seed, the trajectory
            # of the model with the values written into the XML: kcat and Km
            # each, and kcat on the symmetric substrate of
            # symmetry_factor_mm_saturated, whose symmetry factor the
            # refresh must keep.
            symmetricPath = os.path.join(
                nfsimPrePath, "test", "symmetry", "symmetry_factor_mm_saturated.xml"
            )
            for xmlPath, values, simCommand, runOptions in (
                (fixturePath, {"kcat": "4"}, "sim 4 4", "-sim 4 -oSteps 4"),
                (fixturePath, {"Km": "100"}, "sim 4 4", "-sim 4 -oSteps 4"),
                (symmetricPath, {"kcat": "2"}, "sim 1000 2", "-sim 1000 -oSteps 2 -cb"),
            ):
                writtenPath = self._write_parameters(
                    xmlPath, os.path.join(tmpdir, "written.xml"), values
                )
                commands = ["set {0} {1}".format(*item) for item in values.items()]
                commands += ["update", simCommand]
                extraOptions = " -cb" if "-cb" in runOptions else ""
                for seed in range(1, 4):
                    _, scripted = self._run_nfsim_rnf(
                        xmlPath, outputPath, commands, "-seed {0}{1}".format(seed, extraOptions)
                    )
                    writtenOutput = os.path.join(tmpdir, "written.gdat")
                    self._run_nfsim_xml(
                        writtenPath, writtenOutput, "{0} -seed {1}".format(runOptions, seed)
                    )
                    _, written = self._load_gdat(writtenOutput)
                    self.assertTrue(
                        np.array_equal(scripted, written),
                        f"{os.path.basename(xmlPath)} with {values}, seed {seed}: a set before "
                        "the first sim did not give the run with the value written into the XML",
                    )

    def test_multibond_ring_opening_dissociation_can_fire(self):
        # Product molecularity for a unimolecular unbinding rule used to be tested
        # one deleted bond at a time. For a rule that opens a cyclic complex by
        # deleting several bonds at once that is the wrong question: each ring bond
        # alone leaves the partners connected through the others, so the check
        # refused every one of them and the dissociation never fired.
        #
        # 197 copies of the two-bond ring M(h!1,f!2).M(h!2,f!1), whose only reaction
        # is the reverse homodimerization deleting both ring bonds. BNG's
        # generate_network() integrated as ODEs relaxes to about 63 free monomers.
        # Before the fix the monomer count stayed pinned at 0.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring2_homodimer.xml"
        )
        headers, mean = self._mean_final_row(xmlPath, "-sim 200000 -oSteps 2 -bscb", 3)

        # Conservation first: 197 rings is 394 monomer-equivalents of M.
        self.assertAlmostEqual(mean[headers.index("Mtot")], 394.0, delta=1e-6)

        monomers = mean[headers.index("monomers")]
        # The decisive contrast is 0 (trapped) against the ~63 equilibrium, so a
        # generous band still separates the two hypotheses completely.
        self.assertGreater(
            monomers,
            30.0,
            "the two-bond ring did not dissociate (monomers={0:.1f}); the "
            "product-molecularity check is still being applied one bond at a "
            "time".format(monomers),
        )
        self.assertLess(monomers, 110.0)

    def test_singlebond_ring_dissociation_stays_blocked(self):
        # The negative control, and the behavior issues #48 and #61 produced:
        # 100 copies of a size-2 ring whose rule deletes a single L-R bond, which
        # leaves the partners connected through the rest of the cycle. The products
        # do not separate, the network generator drops the reaction, and the ring
        # count must stay at 100 exactly -- no variance across seeds.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring_singlebond.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "ring_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 5 -oSteps 1 -bscb -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                rings = data[-1][headers.index("Ring2")]
                self.assertAlmostEqual(
                    rings,
                    100.0,
                    delta=1e-6,
                    msg="a single-bond break inside a ring fired (Ring2={0}, "
                    "seed={1}); product-molecularity enforcement has "
                    "regressed".format(rings, seed),
                )

    def test_ring_dissociation_stays_blocked_when_the_map_has_no_targets(self):
        # NFsim decides whether a deleted bond must separate its two molecules by
        # following them through the rule's Map into the product patterns. XML
        # written by old versions of BioNetGen (test/tlbr/tlbr.xml is one) gives
        # its MapItems no targetID, so there is nothing to follow. NFsim must then
        # fall back on the rule it used before: one reactant pattern and several
        # product patterns means every deleted bond separates its molecules.
        #
        # This strips the targets from ring_singlebond.xml and requires the ring
        # count to stay at 100, as it does with the targets in place.
        sourcePath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring_singlebond.xml"
        )
        with open(sourcePath, "r") as source:
            xml = source.read()
        stripped, nTargets = re.subn(r' targetID="[^"]*"', "", xml)
        self.assertGreater(nTargets, 0, "ring_singlebond.xml has no map targets")
        with tempfile.TemporaryDirectory() as tmpdir:
            xmlPath = os.path.join(tmpdir, "ring_singlebond_no_targets.xml")
            with open(xmlPath, "w") as target:
                target.write(stripped)
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "ring_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 5 -oSteps 1 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                rings = data[-1][headers.index("Ring2")]
                self.assertAlmostEqual(
                    rings,
                    100.0,
                    delta=1e-6,
                    msg="a ring bond was broken when the rule's map had no targets "
                    "(Ring2={0}, seed={1})".format(rings, seed),
                )

    def test_species_observable_counts_without_a_bookkeeping_flag(self):
        # System.useComplex used to be derived solely from blockSameComplexBinding.
        # A Species-typed observable is tallied by iterating complexes, so run
        # without complex bookkeeping it was counted with tracking disabled and
        # reported a number with no physical ceiling.
        #
        # ring2_homodimer.xml declares the Species observable `dimers` over 197
        # two-bond rings, so the count can never exceed 197. Run with no
        # bookkeeping flag, it used to report ~3612. It must now be physical, and
        # agree with the bookkeeping-enabled run -- this model has no same-complex
        # binding, so the two modes describe the same trajectory.
        #
        # Bookkeeping is on by default now, so the run in which nothing but the
        # observable asks for it is the one given -no-bscb.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring2_homodimer.xml"
        )
        headers, checksOff = self._mean_final_row(
            xmlPath, "-sim 200000 -oSteps 2 -no-bscb", 3
        )
        _, withBscb = self._mean_final_row(xmlPath, "-sim 200000 -oSteps 2 -bscb", 3)

        seeded = 197.0
        dimers = checksOff[headers.index("dimers")]
        self.assertLessEqual(
            dimers,
            seeded,
            "the Species observable reported {0:.1f} dimers with bookkeeping not "
            "requested, but only {1:.0f} rings were ever seeded -- complex tracking "
            "is not on for a model that needs it".format(dimers, seeded),
        )
        self.assertAlmostEqual(
            dimers,
            withBscb[headers.index("dimers")],
            delta=20.0,
            msg="the Species observable disagrees between the -no-bscb run and the "
            "-bscb run, which describe the same trajectory for this model",
        )
        # The molecules themselves were always counted correctly; it is only the
        # complex-level tally that was wrong. Guards against "fixing" the count by
        # perturbing the underlying simulation.
        self.assertAlmostEqual(checksOff[headers.index("Mtot")], 394.0, delta=1e-6)

    def test_ring_bond_dissociation_is_blocked_by_default(self):
        # lanl/bngsim#632. "A.B -> A + B" may fire only when the bonds it deletes
        # separate A from B, and "A + B -> A.B" only when A and B are in different
        # complexes. NFsim applied both checks only when -cb or -bscb was given, so
        # a model run with neither flag broke ring bonds and reported plausible,
        # wrong counts with no warning. Both are now on by default, as they are in
        # BioNetGen's network generator, and -no-bscb turns them off together.
        #
        # ring_closure.xml holds 500 bivalent L and 1000 bivalent R. An L-R pair can
        # close into a two-bond ring and no rule opens one, so the ring is absorbing
        # and every L must end in it: Ring is 500 exactly, at every seed. Ten seeds
        # all reach 500 by t=100. With the checks off, rings open as fast as they
        # close and Ring settles near 50 (48 and 52 at seeds 1 and 2).
        xmlPath = os.path.join(nfsimPrePath, "test", "molecularity", "ring_closure.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            for label, options in [("default", ""), ("cb", "-cb"), ("bscb", "-bscb")]:
                for seed in (1, 2, 3):
                    outPath = os.path.join(tmpdir, "{0}_{1}.gdat".format(label, seed))
                    self._run_nfsim_xml(
                        xmlPath,
                        outPath,
                        "-sim 1000 -oSteps 2 -seed {0} {1}".format(seed, options),
                    )
                    headers, data = self._load_gdat(outPath)
                    rings = data[-1][headers.index("Ring")]
                    self.assertAlmostEqual(
                        rings,
                        500.0,
                        delta=1e-6,
                        msg="Ring ended at {0} instead of 500 ({1}, seed={2}); a "
                        "'+' rule is breaking ring bonds or closing rings inside "
                        "one complex".format(rings, label, seed),
                    )
                    self.assertAlmostEqual(
                        data[-1][headers.index("Lfree")], 0.0, delta=1e-6
                    )

            # The opt-out has to stay reachable, and has to turn off the same
            # thing: this is the count the model gave with no flag before.
            outPath = os.path.join(tmpdir, "checks_off.gdat")
            self._run_nfsim_xml(
                xmlPath, outPath, "-sim 1000 -oSteps 2 -seed 1 -no-bscb"
            )
            headers, data = self._load_gdat(outPath)
            self.assertLess(
                data[-1][headers.index("Ring")],
                250.0,
                "-no-bscb left the molecularity checks on",
            )

    def test_no_bscb_cannot_be_combined_with_cb_or_bscb(self):
        # -no-bscb and -cb/-bscb ask for opposite things. BioNetGen passes -cb
        # unless told complex=>0, so a silent winner in either direction would
        # hand someone the mode they did not ask for.
        xmlPath = os.path.join(nfsimPrePath, "test", "molecularity", "ring_closure.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            for flag in ("-cb", "-bscb"):
                outPath = os.path.join(tmpdir, "conflict.gdat")
                result = self._run_nfsim_xml(
                    xmlPath,
                    outPath,
                    "-sim 1 -oSteps 1 -seed 1 -no-bscb {0}".format(flag),
                    expect_success=False,
                )
                self.assertEqual(
                    result.returncode,
                    1,
                    "-no-bscb {0} was accepted".format(flag),
                )

    def test_no_bscb_lists_each_product_molecule_once(self):
        # Before and after a firing, NFsim takes the molecules it changes, and
        # those near them, out of the observables and puts them back. It lists
        # them by walking out from each reactant to the traversal limit. With
        # -no-bscb two reactants can be in one complex, beyond each other's
        # limit, and the molecules between them were listed twice and added to
        # the Molecules observables twice.
        #
        # no_bscb_conserved_total.xml binds 30 A head to tail and unbinds them.
        # Nothing makes or removes an A, so Atot is 30 at every sample. With
        # -no-bscb it ended between 66 and 111 over 40 seeds.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "no_bscb_conserved_total.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for label, options in [("default", ""), ("no-bscb", "-no-bscb")]:
                for seed in (1, 2, 3):
                    outPath = os.path.join(tmpdir, "{0}_{1}.gdat".format(label, seed))
                    self._run_nfsim_xml(
                        xmlPath,
                        outPath,
                        "-sim 40 -oSteps 80 -seed {0} {1}".format(seed, options),
                    )
                    headers, data = self._load_gdat(outPath)
                    atot = data[:, headers.index("Atot")]
                    self.assertTrue(
                        np.all(atot == 30.0),
                        "the conserved total Atot left 30 (range {0} to {1}, {2}, "
                        "seed={3}); a product molecule was counted twice".format(
                            atot.min(), atot.max(), label, seed
                        ),
                    )

    def test_complex_scoped_function_sees_molecules_bound_during_the_run(self):
        # NFsim's reader used to switch complex bookkeeping on at the point where it
        # met a pattern holding two molecules with no bond between them: a disjoint
        # observable or reactant pattern, or the product of any rule that joins its
        # products with ".". By then the seed molecules existed. Each got a complex
        # of its own and kept its cached "not tracked" flag, so those complexes were
        # never merged when the molecules bound, while the System went on evaluating
        # complex-scoped local functions one complex at a time. Adding such a pattern
        # to a model changed its kinetics.
        #
        # Both fixtures bind one B to each A and flip A at k times the number of B in
        # A's complex, so no A flips before it binds and all 100 flip after. With the
        # late switch all 100 bound and none flipped. It takes -no-bscb to show,
        # because bookkeeping is otherwise on from the start.
        for name in ("complex_scope_dot_product", "complex_scope_disjoint_observable"):
            xmlPath = os.path.join(
                nfsimPrePath, "test", "localFunction", "{0}.xml".format(name)
            )
            with tempfile.TemporaryDirectory() as tmpdir:
                for label, options in [("checks_off", "-no-bscb"), ("default", "")]:
                    for seed in (1, 2, 3):
                        outPath = os.path.join(
                            tmpdir, "{0}_{1}.gdat".format(label, seed)
                        )
                        self._run_nfsim_xml(
                            xmlPath,
                            outPath,
                            "-sim 40 -oSteps 2 -seed {0} {1}".format(seed, options),
                        )
                        headers, data = self._load_gdat(outPath)
                        final = dict(zip(headers, data[-1]))
                        self.assertAlmostEqual(final["Abound"], 100.0, delta=1e-6)
                        self.assertAlmostEqual(
                            final["Aon"],
                            100.0,
                            delta=1e-6,
                            msg="{0} ({1}, seed={2}): {3:.0f} of 100 bound A flipped; "
                            "the local function is not seeing the B that A "
                            "bound".format(name, label, seed, final["Aon"]),
                        )

    def test_assistance_neighborhood_model_adapts_with_checks_on(self):
        # an2.bngl holds an enzyme to a receptor cluster by two bonds at once, its
        # tether and its active site. The rules that break one of them used to write
        # "+" between the products although the other bond still joined them. With
        # the molecularity checks on, such a rule can never fire, so the model froze:
        # all 7030 receptor dimers stayed at their seeded methylation level, m~3.
        #
        # Each rule is now split in two, "+" when the other bond is free and "."
        # when it is bound. Ten seeds leave between 6077 and 6242 dimers at m~3 by
        # t=10. Written that way the model no longer depends on the checks, so
        # -no-bscb must give the same trajectory.
        xmlPath = os.path.join(nfsimPrePath, "test", "AN_chemotaxis", "an2.xml")
        levels = ["R{0}".format(m) for m in range(9)]
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "an2_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 10 -oSteps 2 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                final = dict(zip(headers, data[-1]))
                self.assertAlmostEqual(
                    sum(final[name] for name in levels), 7030.0, delta=1e-6
                )
                self.assertLess(
                    final["R3"],
                    6600.0,
                    "an2 did not adapt (R3={0}, seed={1}); a bond-breaking rule is "
                    "written with '+' while its products stay connected".format(
                        final["R3"], seed
                    ),
                )
                self.assertGreater(final["R3"], 5800.0)

                offPath = os.path.join(tmpdir, "an2_off_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath,
                    offPath,
                    "-sim 10 -oSteps 2 -seed {0} -no-bscb".format(seed),
                )
                _, offData = self._load_gdat(offPath)
                self.assertTrue(
                    np.array_equal(data, offData),
                    "an2 gave a different trajectory with -no-bscb (seed={0})".format(
                        seed
                    ),
                )

    def test_two_reactant_rule_does_not_break_a_ring_bond(self):
        # "A.B + C -> A + B + C" writes "+" between A and B, so it may fire only
        # if deleting the bond leaves them in different complexes. NFsim applied
        # that test only to rules with one reactant pattern, so a rule with two
        # broke ring bonds freely.
        #
        # ring_two_reactants.xml holds 100 A.B pairs joined twice (Ring) and 100
        # joined once (Single). The rule must never fire on a Ring pair and must
        # clear the Single pairs by t=40. BioNetGen's network generator produces
        # exactly that one reaction.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring_two_reactants.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "two_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                rings = data[:, headers.index("Ring")]
                self.assertTrue(
                    np.all(rings == 100.0),
                    "a rule with two reactant patterns broke a ring bond (Ring "
                    "fell to {0}, seed={1})".format(rings.min(), seed),
                )
                self.assertAlmostEqual(
                    data[-1][headers.index("Single")], 0.0, delta=1e-6
                )

    def test_energy_rule_does_not_break_a_ring_bond(self):
        # NFsim builds both directions of an energy (Arrhenius) rule itself. The
        # reverse of "L(a) + R(a) <-> L(a!1).R(a!1)" has "+" between its products,
        # but it was built without recording that, so it was never tested and
        # broke ring bonds.
        #
        # ring_energy_rule.xml holds 100 L.R pairs joined twice (Ring) and 100
        # joined once. The reverse direction must never fire on a Ring pair, and
        # must fire on the others, which settle with about 10 L free. BioNetGen's
        # network generator produces only the reactions of the singly joined pair.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "ring_energy_rule.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "energy_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 5 -oSteps 10 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                rings = data[:, headers.index("Ring")]
                self.assertTrue(
                    np.all(rings == 100.0),
                    "the reverse of an energy rule broke a ring bond (Ring fell "
                    "to {0}, seed={1})".format(rings.min(), seed),
                )
                self.assertGreater(
                    data[:, headers.index("Lfree")].max(),
                    0.0,
                    "the reverse of the energy rule never fired at all",
                )

    def test_dot_between_products_keeps_them_in_one_complex(self):
        # "A.B -> A.B" with a bond deleted says A and B are still in one complex
        # afterwards, so the rule may fire only where something else holds them
        # together. NFsim did not test that at all.
        #
        # dot_products.xml holds 100 D.E pairs joined once (Single) and 100 joined
        # twice (Ring). The rule that deletes the first bond must never fire on a
        # Single pair and must open every Ring pair. A second rule moves a bond
        # from one pair of sites to another, which keeps its molecules together
        # through the bond it adds, and must still fire. BioNetGen's network
        # generator produces exactly those two reactions.
        xmlPath = os.path.join(nfsimPrePath, "test", "molecularity", "dot_products.xml")
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "dot_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                singles = data[:, headers.index("Single")]
                self.assertTrue(
                    np.all(singles == 100.0),
                    "a rule written with '.' pulled its products apart (Single "
                    "fell to {0}, seed={1})".format(singles.min(), seed),
                )
                final = dict(zip(headers, data[-1]))
                self.assertAlmostEqual(final["Opened"], 100.0, delta=1e-6)
                self.assertAlmostEqual(final["ViaY"], 100.0, delta=1e-6)

    def test_dot_rule_is_refused_once_its_complex_has_opened(self):
        # basicModels/v35 seeds 100 three-membered rings C.B.A. One rule deletes
        # the B-C bond and the other deletes the A-C bond, and both write "."
        # between their products. Either can open a ring, but once a ring is
        # open neither may fire again, because it would pull the chain apart.
        # So about half the rings keep each bond: BioNetGen's network integrated
        # as ODEs gives 50.0 for both observables at t=50.
        #
        # NFsim went on firing the first rule on rings the second had opened, and
        # bound_b1 fell to 0.8 (mean of 20 seeds).
        outputDirectory = mfolder
        fileNumber = "35"
        self._bng_generate(outputDirectory, fileNumber)
        headers, mean = self._mean_final_row(
            os.path.join(outputDirectory, "v35.xml"), "-sim 50 -oSteps 2", 5
        )
        # Each ring picks one of two fates with equal odds, so a 5-seed mean has
        # a standard deviation near 2.2. A 15-count band is about 7 of those.
        for name in ("bound_a4", "bound_b1"):
            self.assertAlmostEqual(
                mean[headers.index(name)],
                50.0,
                delta=15.0,
                msg="{0} ended at {1:.1f}, expected about 50".format(
                    name, mean[headers.index(name)]
                ),
            )

    def test_deleting_a_molecule_respects_plus_and_dot_between_what_is_left(self):
        # Deleting a molecule deletes its bonds, so the molecules it was holding
        # together must end up in different complexes where the rule writes "+"
        # between them, and in one complex where it writes ".". NFsim deleted
        # the molecule regardless.
        #
        # delete_molecule_products.xml has 100 chains A-B-C and 100 triangles
        # (A also bonded to C) for each of two rules that delete the middle
        # molecule. "A + C" must fire on the chains and never on the triangles.
        # "E.G" must fire on the triangles and never on the chains. BioNetGen's
        # network generator produces exactly those two reactions.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "delete_molecule_products.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "del_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                for name in ("TrianglePlus", "ChainDot"):
                    counts = data[:, headers.index(name)]
                    self.assertTrue(
                        np.all(counts == 100.0),
                        "a rule deleted a molecule where its products do not allow "
                        "it ({0} fell to {1}, seed={2})".format(
                            name, counts.min(), seed
                        ),
                    )
                final = dict(zip(headers, data[-1]))
                self.assertAlmostEqual(final["ChainPlus"], 0.0, delta=1e-6)
                self.assertAlmostEqual(final["TriangleDot"], 0.0, delta=1e-6)

    def test_three_products_must_all_come_apart(self):
        # "A + B + C" says all three end up in different complexes, so a rule
        # may fire only if no two of them are still connected. NFsim tested only
        # the two molecules of each bond the rule deletes, and the molecules each
        # deleted molecule held, and missed two products that stay bonded to
        # each other.
        #
        # three_products.xml has 100 chains and 100 rings for each of two rules
        # with three products. SplitBonds deletes A's bonds to B and to C;
        # SplitDeleted deletes X and Y from between D and E and D and F. On a
        # ring the last two (B and C, E and F) are also bonded to each other, so
        # neither rule may fire on it: Ring3 and Ring5 stay at 100. Both fire on
        # the chains, which are gone by t=40. BioNetGen's network generator
        # produces exactly those two reactions.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "three_products.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "three_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                for name in ("Ring3", "Ring5"):
                    counts = data[:, headers.index(name)]
                    self.assertTrue(
                        np.all(counts == 100.0),
                        "a rule with three products fired where two of them stay "
                        "bonded ({0} fell to {1}, seed={2})".format(
                            name, counts.min(), seed
                        ),
                    )
                final = dict(zip(headers, data[-1]))
                self.assertAlmostEqual(final["Chain3"], 0.0, delta=1e-6)
                self.assertAlmostEqual(final["Chain5"], 0.0, delta=1e-6)

    def test_dot_holds_for_every_molecule_of_a_split(self):
        # "." within a product pattern applies to every molecule the rule writes
        # there, not only to the two molecules of one bond it deletes. NFsim
        # required "." only between the two molecules of a deleted bond.
        #
        # dot_in_split_products.xml has two rules. JoinEG writes "E.G + F + H"
        # with no bond between E and G: it may fire on the ring where E and G are
        # also bonded (Ring falls to 0) and never on the chain (Chain stays at
        # 100). Bridge writes "P.X.R + Q" with P and R held together only by the
        # X it creates, and must split every P.Q (PQ falls to 0). BioNetGen's
        # network generator produces exactly those two reactions.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "dot_in_split_products.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "dot_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                chain = data[:, headers.index("Chain")]
                self.assertTrue(
                    np.all(chain == 100.0),
                    "a rule fired where two molecules it writes with '.' come "
                    "apart (Chain fell to {0}, seed={1})".format(chain.min(), seed),
                )
                final = dict(zip(headers, data[-1]))
                self.assertAlmostEqual(final["Ring"], 0.0, delta=1e-6)
                self.assertAlmostEqual(final["PQ"], 0.0, delta=1e-6)

    def test_dot_molecule_with_two_candidates_fires_at_the_rule_rate(self):
        # Cut, A(b!1).B(a!1).C() -> A(b).C() + B(a), joins C to the rest of its
        # reactant pattern by "." alone. BioNetGen gives each complex one
        # reaction at rate k however many C could be the pattern's C, so all
        # three species of dot_molecule_two_candidates.xml (one C, two C on A,
        # one C on A and one on B) are cut at k = 1: 100 exp(-1) = 36.8 left at
        # t = 1, by BioNetGen's ODE. A mapping for C made each C a match of its
        # own and cut the species with two C on A at 2k (13.5 left), with or
        # without -no-bscb.
        #
        # Each count is binomial with standard deviation 4.8, so a 5-seed mean
        # has 2.2. An 11-count band is 5 of those, and leaves 13.5 outside it.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "dot_molecule_two_candidates.xml"
        )
        for label, options in [("default", ""), ("no-bscb", "-no-bscb")]:
            headers, mean = self._mean_final_row(
                xmlPath, "-sim 1 -oSteps 1 {0}".format(options), 5
            )
            for name in ("One", "Two", "Split"):
                self.assertAlmostEqual(
                    mean[headers.index(name)],
                    100.0 * np.exp(-1.0),
                    delta=11.0,
                    msg="{0} ended at {1:.1f} ({2}), expected about 36.8; a "
                    "complex is cut once per candidate".format(
                        name, mean[headers.index(name)], label
                    ),
                )

    def test_rule_whose_products_are_never_joined_does_not_fire(self):
        # "." between products says they end up in one complex. A rule that writes
        # an A and a newly created B that way without bonding them can never make
        # it true, and BioNetGen generates no reactions for it. NFsim fired it.
        #
        # products_never_joined.xml has such a rule (Loose) next to one that does
        # bond what it creates (Bridge). Loose must never fire, so no A reaches
        # s~1, and Bridge must bridge all 100 A by t=40.
        xmlPath = os.path.join(
            nfsimPrePath, "test", "molecularity", "products_never_joined.xml"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            for seed in (1, 2, 3):
                outPath = os.path.join(tmpdir, "loose_{0}.gdat".format(seed))
                self._run_nfsim_xml(
                    xmlPath, outPath, "-sim 40 -oSteps 4 -seed {0}".format(seed)
                )
                headers, data = self._load_gdat(outPath)
                aon = data[:, headers.index("Aon")]
                self.assertTrue(
                    np.all(aon == 0.0),
                    "a rule fired although nothing joins the molecules it writes as "
                    "one complex (Aon rose to {0}, seed={1})".format(aon.max(), seed),
                )
                self.assertAlmostEqual(
                    data[-1][headers.index("Bridged")], 100.0, delta=1e-6
                )

    def test_pure_context_reactant_is_counted_once_per_complex(self):
        # Issue #87. BioNetGen gives a reactant pattern the rule does not transform
        # one reaction instance per matching complex, however many molecules inside
        # that complex match it, because every embedding yields the identical
        # reaction. NFsim enumerated matches per molecule, so a homodimeric
        # catalyst drove its rule twice as fast as a heterodimeric one and a
        # homotrimer ring three times as fast.
        #
        # Every pool below carries the same intended per-substrate rate
        # mu = kcat*E0 = 2.5e-4, so the oracle is BNG's own generated network
        # integrated as ODEs: X0*exp(-mu*t) = 4000*exp(-0.5) = 2426.1. The
        # Michaelis-Menten pair has no closed form and lands at 2344.8.
        xmlPath = os.path.join(nfsimPrePath, "test", "context", "context_symmetry.xml")
        headers, mean = self._mean_final_row(xmlPath, "-sim 2000 -oSteps 2 -cb", 10)

        expected = 4000.0 * np.exp(-0.5)
        expectedMM = 2344.8
        # Per-seed scatter is ~30 counts, so a 10-seed mean has sigma ~10. A +/-100
        # band is ~10 sigma wide and leaves every over-counted value (~1471 at 2x,
        # ~893 at 3x) more than 900 counts outside it.
        tolerance = 100.0

        pools = [
            ("Dim_sym", "homodimer catalyst, constant rate", expected),
            ("Fn_sym", "homodimer catalyst, global function", expected),
            ("Dor_sym", "homodimer catalyst, local function", expected),
            ("Mm_sym", "symmetric enzyme, Michaelis-Menten", expectedMM),
            ("Ring_sym", "homotrimer ring catalyst (3x, not 2x)", expected),
            ("Sub_subunit", "single-subunit pattern against a homodimer", expected),
            # The load-bearing case: a single-molecule pattern against a complex
            # holding two *distinguishable* copies. No automorphism anywhere, and
            # still over-counted -- which rules out embeddings/|Aut(pattern)|.
            ("Sub_scaffold", "two distinguishable copies, no symmetry at all", expected),
            # Sharper still: single-molecule pattern against a homotrimer ring, so
            # embeddings/|Aut| would say 3, a hardcoded factor of two 1.5, and
            # once-per-complex 1. BNG says 1.
            ("Sub_trimer", "single-molecule pattern against a homotrimer ring", expected),
        ]
        for name, description, want in pools:
            got = mean[headers.index(name)]
            self.assertAlmostEqual(
                got,
                want,
                delta=tolerance,
                msg="{0} ({1}) ended at {2:.1f}, expected about {3:.1f}; a value "
                "near 1471 means two matching molecules in one complex were "
                "counted as two reaction instances, near 893 means three".format(
                    name, description, got, want
                ),
            )

        # Needs no oracle: two catalysts present at the same complex count and
        # carrying the same rate constant must give the same rate, whatever the
        # rate law.
        for multi, single, rateLaw in [
            ("Dim_sym", "Dim_asym", "constant rate"),
            ("Ring_sym", "Ring_asym", "constant rate, trimer ring"),
            ("Fn_sym", "Fn_asym", "global function"),
            ("Dor_sym", "Dor_asym", "local function"),
            ("Mm_sym", "Mm_asym", "Michaelis-Menten"),
        ]:
            many = mean[headers.index(multi)]
            one = mean[headers.index(single)]
            self.assertAlmostEqual(
                many,
                one,
                delta=2 * tolerance,
                msg="{0}: multi-subunit catalyst ended at {1:.1f}, single-subunit "
                "control at {2:.1f}".format(rateLaw, many, one),
            )

    def test_a_transformed_symmetric_pattern_keeps_both_of_its_sites(self):
        # The other direction, and the reason "which reactants are pure context"
        # has to be decided before finalize() appends its placeholder. Bind_sym's
        # catalyst dimer IS transformed -- one half of it binds -- so its two
        # halves are two genuinely distinct reactive sites and two distinct
        # reactions. BNG agrees explicitly: the generated network gives this rule
        # 2*kb where the heterodimer control gets kb.
        #
        # NFsim marks the second partner of a binding with an EMPTY transform, the
        # same type finalize() uses for its placeholder, so deciding pure context
        # from the transformation types afterwards misclassifies exactly this rule
        # and erases its factor of two -- landing it on top of its own control.
        xmlPath = os.path.join(nfsimPrePath, "test", "context", "context_symmetry.xml")
        headers, mean = self._mean_final_row(xmlPath, "-sim 2000 -oSteps 2 -cb", 10)

        sym = mean[headers.index("Bind_sym")]
        asym = mean[headers.index("Bind_asym")]
        self.assertAlmostEqual(
            sym,
            218.0,
            delta=25.0,
            msg="Bind_sym ended at {0:.1f}, expected about 218. A value near its "
            "control ({1:.1f}) means per-complex counting reached a reactant the "
            "rule transforms and divided out a factor BNG put there on "
            "purpose".format(sym, asym),
        )
        self.assertAlmostEqual(
            asym,
            320.0,
            delta=30.0,
            msg="Bind_asym ended at {0:.1f}, expected about 320. This rule has one "
            "reactive site and one matching molecule per complex, so nothing here "
            "should move it".format(asym),
        )
        # Guard the pair: the two assertions above only discriminate while the
        # two-site arm actually runs faster than its control.
        self.assertGreater(
            asym - sym,
            50.0,
            "Bind_sym and Bind_asym have converged -- this pair no longer tells a "
            "transformed pattern's real multiplicity from a context over-count",
        )

    def test_a_species_deleted_whole_goes_once_per_complex(self):
        # A rule that deletes a whole species (no DeleteMolecules) removes the
        # complex its match sits in, and BioNetGen's network gives it one
        # reaction per complex at the rule's rate, however many matches the
        # complex holds. NFsim's reactant list holds one entry per match, so it
        # fired such a rule once per match: a homodimer at 2k, a 4-ring at 4k,
        # M() -> 0 on M.N.M at 2k. Each pool starts at 2000 complexes with one
        # rule at k = 1e-3, so the complexes left at t = 500 are
        # Binomial(2000, exp(-0.5)), mean 1213.1 (446.3 for the local-function
        # pool, which BioNetGen rates at 3k). Run with complexes tracked and,
        # with -no-bscb and only Molecules observables, without.
        xmlPath = os.path.join(nfsimPrePath, "test", "perComplex",
                               "whole_complex_deletion.xml")
        expected = 2000.0 * np.exp(-0.5)
        # Per-seed scatter is about 22 complexes, so a 10-seed mean has sigma
        # about 7; the over-counted values (736 at 2k, 271 at 4k, 100 at 6k) are
        # far outside a band of 50.
        tolerance = 50.0
        pools = [
            # observable, molecules per complex, expected complexes, what it is
            ("A_m", 2, expected, "homodimer A(d!1).A(d!1) -> 0"),
            ("R_m", 4, expected, "4-ring -> 0"),
            ("N_m", 1, expected, "M() -> 0 on M(s~a).N.M(s~b)"),
            ("Qbound", 2, expected, "Q() -> 0 on Q.Q, beside Q monomers"),
            ("G_m", 2, expected, "homodimer, global function rate"),
            ("H_m", 2, expected, "homodimer + catalyst, two reactants"),
            ("K_m", 1, 2000.0 * np.exp(-1.5), "%x:L() -> 0, local function"),
            ("J_m", 2, expected, "{MatchOnce} homodimer -> 0"),
            ("T_m", 2, 1000.0, "homodimer at kT = 2 TotalRate (control)"),
            ("Qfree", 1, expected, "Q() -> 0 on Q monomers (control)"),
            ("C_m", 1, expected, "heterodimer (control)"),
            ("B_m", 2, expected, "homodimer with DeleteMolecules (control)"),
            ("Z_m", 1, expected, "Z(s!1,s!2).P(z!1).P(z!2), Z first (control)"),
            ("N2_m", 1, expected, "M2(s~a) -> 0, one match (control)"),
        ]
        for options in ("", "-no-bscb"):
            headers, mean = self._mean_final_row(
                xmlPath, "-sim 500 -oSteps 2 {0}".format(options), 10
            )
            for name, per, want, description in pools:
                got = mean[headers.index(name)] / per
                self.assertAlmostEqual(
                    got,
                    want,
                    delta=tolerance,
                    msg="{0} ({1}) left {2:.1f} complexes, expected about {3:.1f} "
                    "(options '{4}'); 736 means a complex holding two matches "
                    "went at 2k".format(name, description, got, want, options),
                )

    def test_match_once_counts_a_complex_once(self):
        # MatchOnce asks for one reaction per complex, as BioNetGen's network
        # gives it. NFsim's count for it never took effect (a reactant list notes
        # that its matches may share a complex only for a pure context reactant),
        # and a local-function rule dropped MatchOnce with a warning, so both ran
        # once per match. Pools of 2000 homodimers at k = 1e-3, to t = 500:
        # Jmo and JLmo flip 2000*(1-exp(-0.5)) = 786.9 subunits, Wpl (no
        # MatchOnce) 2000*(1-exp(-1)) = 1264.2, and Uctx makes k*2000*t = 1000 Z
        # with its dimer as pure context, which NFsim counts per complex already
        # while it tracks complexes (#87) and MatchOnce must count without them.
        xmlPath = os.path.join(nfsimPrePath, "test", "perComplex", "match_once.xml")
        pools = [
            ("J1", 2000.0 * (1.0 - np.exp(-0.5)), "{MatchOnce} state change"),
            ("W1", 2000.0 * (1.0 - np.exp(-1.0)), "the same without MatchOnce (control)"),
            ("Zt", 1000.0, "{MatchOnce} pure context dimer"),
            ("JL1", 2000.0 * (1.0 - np.exp(-0.5)), "{MatchOnce} local-function rule"),
        ]
        for options in ("", "-no-bscb"):
            headers, mean = self._mean_final_row(
                xmlPath, "-sim 500 -oSteps 2 {0}".format(options), 10
            )
            for name, want, description in pools:
                got = mean[headers.index(name)]
                self.assertAlmostEqual(
                    got,
                    want,
                    delta=50.0,
                    msg="{0} ({1}) ended at {2:.1f}, expected about {3:.1f} "
                    "(options '{4}')".format(name, description, got, want, options),
                )
        # The same on a disjoint pattern, A(x~0).B(y~0), matched twice in each
        # complex: NFsim keeps the second match as a clone of the first, and
        # the count of matches in a complex has to include it.
        headers, mean = self._mean_final_row(
            os.path.join(nfsimPrePath, "test", "perComplex", "match_once_disjoint.xml"),
            "-sim 500 -oSteps 2", 10,
        )
        self.assertAlmostEqual(
            mean[headers.index("Ax1")], 2000.0 * (1.0 - np.exp(-0.5)), delta=50.0,
            msg="MatchOnce disjoint pattern flipped {0:.1f}, expected about "
            "786.9".format(mean[headers.index("Ax1")]),
        )
        # And on rules whose reaction centre is a symmetric component, which
        # NFsim splits into one reaction per permutation: the matches of a
        # complex are spread over those reactions and have to be counted over
        # those of them that differ in that reactant's own components. Kdd
        # splits K and deletes a D dimer whole: the dimer's two matches are
        # counted in each permutation alone. Pone and Pbth split both of their
        # reactants into four permutations; a MatchOnce reactant is counted
        # over the two that permute it. The values are BioNetGen's network as
        # ODEs at t = 500; master gives about 1580, 3150, 1550, 870, 1140 and
        # 1140 for the first six.
        headers, mean = self._mean_final_row(
            os.path.join(nfsimPrePath, "test", "perComplex", "match_once_symmetric.xml"),
            "-sim 500 -oSteps 2", 10,
        )
        for name, per, want in [("G1", 1, 967.3), ("T1", 1, 999.6), ("Lb", 1, 1217.5),
                                ("Dt", 2, 1275.5), ("P1", 1, 712.4), ("P21", 1, 395.2),
                                ("P31", 1, 1142.9)]:
            got = mean[headers.index(name)] / per
            self.assertAlmostEqual(
                got, want, delta=50.0,
                msg="{0} ended at {1:.1f}, expected about {2:.1f} (a symmetric "
                "reaction centre)".format(name, got, want),
            )

    def test_michaelis_menten_rule_counted_per_complex_is_refused(self):
        # A Michaelis-Menten law is not linear in its substrate count, so a
        # substrate counted once per match, where BioNetGen counts it once per
        # complex, cannot be thinned back as the rule fires. NFsim stops with an
        # error when such a rule picks a complex that holds two matches: a
        # homodimer it deletes whole, and a MatchOnce homodimer. A rule whose
        # substrate complex holds one match runs, and agrees with BioNetGen's
        # network integrated as ODEs (568.3, 568.3 and 593.0 left at t = 100).
        fixtureDir = os.path.join(nfsimPrePath, "test", "perComplex")
        with tempfile.TemporaryDirectory() as tmpdir:
            for name in ("mm_whole_complex_deletion", "mm_match_once"):
                result = self._run_nfsim_xml(
                    os.path.join(fixtureDir, name + ".xml"),
                    os.path.join(tmpdir, name + ".gdat"),
                    "-sim 100 -oSteps 2 -seed 1",
                    expect_success=False,
                )
                self.assertNotEqual(result.returncode, 0, name)
        headers, mean = self._mean_final_row(
            os.path.join(fixtureDir, "mm_one_match.xml"), "-sim 100 -oSteps 2", 10
        )
        for name, want in [("Qt", 568.3), ("Ct", 568.3), ("S2t", 593.0)]:
            self.assertAlmostEqual(
                mean[headers.index(name)], want, delta=40.0,
                msg="{0} ended at {1:.1f}, expected about {2:.1f}".format(
                    name, mean[headers.index(name)], want),
            )

    def test_tfun_inline_time_outputs_expected_global_function(self):
        outputDirectory = mfolder
        fileNumber = "44"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v44_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Inline time TFUN fixture produced no NFsim output"
        )
        self.assertIn(
            "tfun_rate()", headers, "Inline time TFUN output missing tfun_rate() column"
        )
        tfunIdx = headers.index("tfun_rate()")
        expected = 10.0 * np.clip(nf[:, 0], 0.0, 2.0)
        self.assertTrue(
            np.allclose(nf[:, tfunIdx], expected),
            "Inline time TFUN output did not match expected linear interpolation",
        )

    def test_tfun_parameter_counter_outputs_expected_global_function(self):
        outputDirectory = mfolder
        fileNumber = "45"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v45_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Parameter-counter TFUN fixture produced no NFsim output"
        )
        self.assertIn(
            "tfun_rate()",
            headers,
            "Parameter-counter TFUN output missing tfun_rate() column",
        )
        tfunIdx = headers.index("tfun_rate()")
        self.assertTrue(
            np.allclose(nf[:, tfunIdx], 10.0),
            "Parameter-counter TFUN output should stay fixed at the interpolated parameter value",
        )

    def test_tfun_file_time_outputs_expected_global_function(self):
        outputDirectory = mfolder
        fileNumber = "46"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v46_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "File-backed time TFUN fixture produced no NFsim output"
        )
        self.assertIn(
            "tfun_rate()",
            headers,
            "File-backed time TFUN output missing tfun_rate() column",
        )
        tfunIdx = headers.index("tfun_rate()")
        expected = 10.0 * np.clip(nf[:, 0], 0.0, 2.0)
        self.assertTrue(
            np.allclose(nf[:, tfunIdx], expected),
            "File-backed time TFUN output did not match expected linear interpolation",
        )

    def _run_v46_with_tfun_file(self, tmpdir, dataPath):
        # v46.xml with its file="" attribute pointed at another data file.
        # Returns the process and the output path, which exists if NFsim ran.
        with open(os.path.join(mfolder, "v46.xml"), "r") as f:
            xml = f.read()
        old = 'file="basicModels/tfun_time_linear.tfun"'
        self.assertIn(old, xml)
        name = os.path.splitext(os.path.basename(dataPath))[0]
        xmlPath = os.path.join(tmpdir, name + ".xml")
        with open(xmlPath, "w") as f:
            f.write(xml.replace(old, 'file="{0}"'.format(os.path.abspath(dataPath))))
        outputPath = os.path.join(tmpdir, name + ".gdat")
        result = subprocess.run(
            [nfsimPath, "-xml", xmlPath, "-o", outputPath, "-sim", "2", "-oSteps", "4",
             "-ogf", "-seed", "1"] + withExtraRunOptions([]),
            capture_output=True, text=True, timeout=60,
        )
        return result, outputPath

    def test_tfun_file_reads_bionetgen_header_and_comments(self):
        # BioNetGen's .tfun files open with a '#' header that names the two
        # columns, and may hold '#' comment lines and blank lines. The data file
        # was read as a stream of number pairs, so the header was refused. The
        # fixture is read with each of the three line ends.
        with open(os.path.join(mfolder, "tfun_time_linear_bng.tfun"), "rb") as f:
            text = f.read().replace(b"\r\n", b"\n")  # however git checked it out
        with tempfile.TemporaryDirectory() as tmpdir:
            for label, end in (("lf", b"\n"), ("crlf", b"\r\n"), ("cr", b"\r")):
                with self.subTest(line_end=label):
                    dataPath = os.path.join(tmpdir, "tfun_bng_{0}.tfun".format(label))
                    with open(dataPath, "wb") as f:
                        f.write(text.replace(b"\n", end))
                    result, outputPath = self._run_v46_with_tfun_file(tmpdir, dataPath)
                    self.assertTrue(
                        os.path.exists(outputPath), result.stdout[-2000:] + result.stderr[-2000:]
                    )
                    headers, nf = self._load_gdat(outputPath)
                    tfunIdx = headers.index("tfun_rate()")
                    self.assertTrue(
                        np.allclose(nf[:, tfunIdx], 10.0 * np.clip(nf[:, 0], 0.0, 2.0)),
                        "A .tfun file with a header and comments did not give the ramp of "
                        "tfun_time_linear.tfun",
                    )

    def test_tfun_file_line_without_two_numbers_is_refused(self):
        # One point per line. Read as a stream of number pairs, '0 0 / 1 / 2 20'
        # became the points (0, 0) and (1, 2), and the run went on; a third
        # column shifted the pairs the same way. Each is refused, naming the
        # file and the line.
        with tempfile.TemporaryDirectory() as tmpdir:
            for dataFile, line in (("invalid_tfun_missing_value.tfun", 2),
                                   ("invalid_tfun_extra_value.tfun", 1)):
                with self.subTest(dataFile=dataFile):
                    result, outputPath = self._run_v46_with_tfun_file(
                        tmpdir, os.path.join(mfolder, dataFile)
                    )
                    text = result.stdout + result.stderr
                    self.assertFalse(os.path.exists(outputPath), "NFsim ran with " + dataFile)
                    self.assertIn(
                        "{0}, line {1}: expected two numbers".format(dataFile, line),
                        text, text[-2000:],
                    )

    def test_tfun_function_counter_model_runs(self):
        outputDirectory = mfolder
        fileNumber = "47"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v47_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Function-counter TFUN fixture produced no NFsim output"
        )
        self.assertTrue(
            np.isfinite(nf).all(),
            "Function-counter TFUN fixture produced non-finite output",
        )
        self.assertIn(
            "driver_fn()",
            headers,
            "Function-counter TFUN output missing driver_fn() column",
        )
        driverIdx = headers.index("driver_fn()")
        self.assertTrue(
            np.allclose(nf[:, driverIdx], 1.0),
            "Function-counter driver function should remain constant at 1.0",
        )

    def test_tfun_observable_counter_outputs_bounded_values(self):
        outputDirectory = mfolder
        fileNumber = "48"

        self._bng_generate(outputDirectory, fileNumber)
        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v48_nf.gdat"))
        self.assertTrue(
            len(nf) > 0, "Observable-counter TFUN fixture produced no NFsim output"
        )
        self.assertIn(
            "tfun_rate()",
            headers,
            "Observable-counter TFUN output missing tfun_rate() column",
        )
        tfunIdx = headers.index("tfun_rate()")
        self.assertAlmostEqual(
            nf[0, tfunIdx],
            0.0,
            places=7,
            msg="Observable-counter TFUN should start at zero when X_phos is zero",
        )
        self.assertTrue(
            np.all((nf[:, tfunIdx] >= 0.0) & (nf[:, tfunIdx] <= 20.0)),
            "Observable-counter TFUN output should stay within the configured interpolation range",
        )

    def test_tfun_invalid_method_is_rejected(self):
        xmlPath = os.path.join(mfolder, "invalid_tfun_bad_method.xml")
        outputPath = os.path.join(mfolder, "invalid_tfun_bad_method_nf.gdat")
        self._run_nfsim_xml(
            xmlPath, outputPath, "-sim 2 -oSteps 2 -ogf -seed 1", expect_success=False
        )

    def test_tfun_bionetgen_expr_fixture_outputs_expected_global_functions(self):
        outputDirectory = mfolder
        fileNumber = "49"

        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 2 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v49_nf.gdat"))
        self.assertTrue(
            len(nf) > 0,
            "BioNetGen-style TFUN expression fixture produced no NFsim output",
        )

        expected_columns = [
            "f_simple()",
            "f_divided()",
            "f_scaled()",
            "f_complex()",
            "Xtot",
        ]
        for column in expected_columns:
            self.assertIn(
                column,
                headers,
                f"BioNetGen-style TFUN expression output missing {column} column",
            )

        base = np.array([1.0, 2.0, 4.0])
        simpleIdx = headers.index("f_simple()")
        dividedIdx = headers.index("f_divided()")
        scaledIdx = headers.index("f_scaled()")
        complexIdx = headers.index("f_complex()")
        xtotIdx = headers.index("Xtot")

        self.assertTrue(
            np.allclose(nf[:, simpleIdx], base),
            "BioNetGen-style TFUN simple output did not match expected values",
        )
        self.assertTrue(
            np.allclose(nf[:, dividedIdx], base / 10.0),
            "BioNetGen-style TFUN divided output did not match expected values",
        )
        self.assertTrue(
            np.allclose(nf[:, scaledIdx], base * 10.0),
            "BioNetGen-style TFUN scaled output did not match expected values",
        )
        self.assertTrue(
            np.allclose(nf[:, complexIdx], (base + 5.0) / 10.0),
            "BioNetGen-style TFUN complex output did not match expected values",
        )
        self.assertTrue(
            np.all(np.diff(nf[:, xtotIdx]) >= 0.0),
            "BioNetGen-style TFUN zero-order production output should be non-decreasing",
        )

    def test_legacy_tfun_placeholder_defaults_to_step_interpolation(self):
        outputDirectory = mfolder
        fileNumber = "50"

        self._run_nfsim(outputDirectory, fileNumber, "-sim 2 -oSteps 4 -ogf -seed 1")

        headers, nf = self._load_gdat(os.path.join(outputDirectory, "v50_nf.gdat"))
        self.assertTrue(len(nf) > 0, "Legacy TFUN fixture produced no NFsim output")
        self.assertIn(
            "legacy_tfun_rate()",
            headers,
            "Legacy TFUN output missing legacy_tfun_rate() column",
        )
        tfunIdx = headers.index("legacy_tfun_rate()")
        expected = np.where(nf[:, 0] < 1.0, 0.0, np.where(nf[:, 0] < 2.0, 10.0, 20.0))
        self.assertTrue(
            np.allclose(nf[:, tfunIdx], expected),
            "Legacy TFUN placeholder should default to step interpolation when method is omitted",
        )

    def test_seeded_picks_are_not_tied_to_the_choice_of_rule(self):
        # -seed used to seed the reactant-pick generator and the System's
        # generator with the same value, so a bimolecular rule's reactant was
        # picked with the number that chose the rule (issue #124). A(t~0) and
        # A(t~1) bind at the same rate, about 86 each by t = 0.1; the bias gave
        # about 7.5 and 166.
        xmlPath = os.path.join(nfsimPrePath, "validate", "regressions",
                               "issue124_pick_bias.xml")
        outputPath = os.path.join(mfolder, "issue124_pick_bias_nf.gdat")
        a0, a1 = [], []
        for seed in range(1, 21):
            self._run_nfsim_xml(
                xmlPath, outputPath, f"-sim 0.1 -oSteps 1 -seed {seed}")
            row = np.loadtxt(outputPath, comments="#")[-1]
            a0.append(row[1])
            a1.append(row[2])
        meanA0, meanA1 = np.mean(a0), np.mean(a1)
        self.assertLess(
            abs(meanA0 - meanA1), 30,
            f"A(t~0) and A(t~1) bound {meanA0:.1f} and {meanA1:.1f}; "
            "expected about equal")

    def test_unseeded_runs_differ(self):
        # Without -seed, each run picks its own seed (issue #124); before, the
        # System was seeded with 0 and every unseeded run drew the same
        # waiting times and choices of rule.
        xmlPath = os.path.join(nfsimPrePath, "validate", "regressions",
                               "issue124_pick_bias.xml")
        outputPath = os.path.join(mfolder, "issue124_unseeded_nf.gdat")
        rows = set()
        for _ in range(5):
            self._run_nfsim_xml(xmlPath, outputPath, "-sim 0.1 -oSteps 1")
            rows.add(tuple(np.loadtxt(outputPath, comments="#")[-1]))
        self.assertGreater(len(rows), 1, "five unseeded runs were identical")

    def _mean_final_count(self, name, runOptions, column, seeds=range(1, 21)):
        xmlPath = os.path.join(nfsimPrePath, "validate", "regressions",
                               name + ".xml")
        outputPath = os.path.join(mfolder, name + "_nf.gdat")
        values = []
        for seed in seeds:
            self._run_nfsim_xml(xmlPath, outputPath,
                                f"{runOptions} -seed {seed}")
            rows = np.atleast_2d(np.loadtxt(outputPath, comments="#"))
            values.append(rows[-1][column])
        return np.mean(values)

    def test_slow_rule_fires_after_fast_rule_empties(self):
        # A 1e-6 birth beside a fast A + B -> C. The running total of
        # propensities used to round to 0 once the fast rule emptied, so D
        # stayed at 0; the expected mean at t = 2e7 is 20 (issue #123).
        for runOptions in ("-sim 2e7 -oSteps 1", "-sim 2e7 -oTimes 2e7"):
            meanD = self._mean_final_count(
                "issue123_slow_beside_fast", runOptions, 2)
            self.assertTrue(
                14 < meanD < 26,
                f"mean D = {meanD:.2f} with {runOptions}; expected about 20")

    def test_small_total_propensity_still_fires(self):
        # Totals of 1e-9 or less used to fire nothing (issue #123). A 5e-10
        # birth over 4e10 gives D = 20 on average.
        meanD = self._mean_final_count(
            "issue123_tiny_birth", "-sim 4e10 -oSteps 1", 2)
        self.assertTrue(14 < meanD < 26,
                        f"mean D = {meanD:.2f}; expected about 20")
        # A 1e-10 decay of 100 A over 5e10 leaves 100 e^-5 = 0.67 on average;
        # it used to stop at 10, where the total reached 1e-9.
        meanA = self._mean_final_count(
            "issue123_tiny_decay", "-sim 5e10 -oSteps 1", 1)
        self.assertLess(meanA, 3, f"mean A = {meanA:.2f}; expected about 0.67")

    def test_rulemonkey_mode_flags_accepted(self):
        # Both -rm and -rulemonkey flags run cleanly under the RuleMonkey 3.x implementation.
        xmlPath = os.path.join(nfsimPrePath, "validate", "regressions",
                               "issue107_connect_rulemonkey_ring.xml")
        for flag in ("-rm", "-rulemonkey"):
            outputPath = os.path.join(mfolder, "issue116_rm_ok_nf.gdat")
            self._run_nfsim_xml(
                xmlPath, outputPath, f"-sim 1 -oSteps 1 -seed 1 {flag}",
                expect_success=True)
            rows = np.atleast_2d(np.loadtxt(outputPath, comments="#"))
            self.assertGreaterEqual(rows.shape[0], 2)

    def test_rulemonkey_issue116_no_crashes(self):
        # All four models that crashed with SIGSEGV under -rm / -cb -rm in issue #116
        # (part 3) must complete cleanly with exit status 0.
        models = [
            os.path.join(nfsimPrePath, "test", "context", "context_symmetry.xml"),
            os.path.join(nfsimPrePath, "validate", "regressions", "issue104.xml"),
            os.path.join(nfsimPrePath, "validate", "basicModels", "v27.xml"),
            os.path.join(nfsimPrePath, "validate", "basicModels", "v28.xml"),
        ]
        for xmlPath in models:
            if not os.path.exists(xmlPath):
                continue
            base = os.path.splitext(os.path.basename(xmlPath))[0]
            for extra in ("-rm", "-cb -rm"):
                outputPath = os.path.join(mfolder, f"issue116_{base}_rm.gdat")
                self._run_nfsim_xml(
                    xmlPath, outputPath, f"-sim 2 -oSteps 2 -seed 1 {extra}",
                    expect_success=True)

    def test_rulemonkey_issue116_distant_split(self):
        # Issue #116 part 2: A and B are tethered across a 10-molecule chain that
        # breaks rapidly in the middle (far beyond automatic UTL). Under RuleMonkey 3.x
        # semantics, phos's propensity is not zeroed by same-complex pair subtraction,
        # so once brk splits the chain, A is phosphorylated at automatic UTL.
        xml_content = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="issue116_distant_split">
    <ListOfParameters>
      <Parameter id="kbrk" type="Constant" value="100"/>
      <Parameter id="kphos" type="Constant" value="1"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A">
        <ListOfComponentTypes>
          <ComponentType id="p"/>
          <ComponentType id="s">
            <ListOfAllowedStates>
              <AllowedState id="U"/>
              <AllowedState id="P"/>
            </ListOfAllowedStates>
          </ComponentType>
        </ListOfComponentTypes>
      </MoleculeType>
      <MoleculeType id="B">
        <ListOfComponentTypes>
          <ComponentType id="p"/>
        </ListOfComponentTypes>
      </MoleculeType>
      <MoleculeType id="P">
        <ListOfComponentTypes>
          <ComponentType id="l"/>
          <ComponentType id="r"/>
          <ComponentType id="x"/>
          <ComponentType id="t">
            <ListOfAllowedStates>
              <AllowedState id="a"/>
              <AllowedState id="b"/>
            </ListOfAllowedStates>
          </ComponentType>
        </ListOfComponentTypes>
      </MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="1" name="chain">
        <ListOfMolecules>
          <Molecule id="S1_A" name="A">
            <ListOfComponents>
              <Component id="S1_A_p" name="p" numberOfBonds="1"/>
              <Component id="S1_A_s" name="s" state="U" numberOfBonds="0"/>
            </ListOfComponents>
          </Molecule>
          <Molecule id="S1_P1" name="P"><ListOfComponents>
            <Component id="S1_P1_l" name="l" numberOfBonds="0"/>
            <Component id="S1_P1_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P1_x" name="x" numberOfBonds="1"/>
            <Component id="S1_P1_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P2" name="P"><ListOfComponents>
            <Component id="S1_P2_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P2_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P2_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P2_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P3" name="P"><ListOfComponents>
            <Component id="S1_P3_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P3_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P3_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P3_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P4" name="P"><ListOfComponents>
            <Component id="S1_P4_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P4_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P4_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P4_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P5" name="P"><ListOfComponents>
            <Component id="S1_P5_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P5_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P5_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P5_t" name="t" state="b" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P6" name="P"><ListOfComponents>
            <Component id="S1_P6_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P6_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P6_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P6_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P7" name="P"><ListOfComponents>
            <Component id="S1_P7_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P7_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P7_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P7_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P8" name="P"><ListOfComponents>
            <Component id="S1_P8_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P8_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P8_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P8_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P9" name="P"><ListOfComponents>
            <Component id="S1_P9_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P9_r" name="r" numberOfBonds="1"/>
            <Component id="S1_P9_x" name="x" numberOfBonds="0"/>
            <Component id="S1_P9_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_P10" name="P"><ListOfComponents>
            <Component id="S1_P10_l" name="l" numberOfBonds="1"/>
            <Component id="S1_P10_r" name="r" numberOfBonds="0"/>
            <Component id="S1_P10_x" name="x" numberOfBonds="1"/>
            <Component id="S1_P10_t" name="t" state="a" numberOfBonds="0"/>
          </ListOfComponents></Molecule>
          <Molecule id="S1_B" name="B">
            <ListOfComponents>
              <Component id="S1_B_p" name="p" numberOfBonds="1"/>
            </ListOfComponents>
          </Molecule>
        </ListOfMolecules>
        <ListOfBonds>
          <Bond id="S1_B0" site1="S1_A_p" site2="S1_P1_x"/>
          <Bond id="S1_B1" site1="S1_P1_r" site2="S1_P2_l"/>
          <Bond id="S1_B2" site1="S1_P2_r" site2="S1_P3_l"/>
          <Bond id="S1_B3" site1="S1_P3_r" site2="S1_P4_l"/>
          <Bond id="S1_B4" site1="S1_P4_r" site2="S1_P5_l"/>
          <Bond id="S1_B5" site1="S1_P5_r" site2="S1_P6_l"/>
          <Bond id="S1_B6" site1="S1_P6_r" site2="S1_P7_l"/>
          <Bond id="S1_B7" site1="S1_P7_r" site2="S1_P8_l"/>
          <Bond id="S1_B8" site1="S1_P8_r" site2="S1_P9_l"/>
          <Bond id="S1_B9" site1="S1_P9_r" site2="S1_P10_l"/>
          <Bond id="S1_B10" site1="S1_P10_x" site2="S1_B_p"/>
        </ListOfBonds>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="brk" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules>
              <Molecule id="RR1_RP1_M1" name="P">
                <ListOfComponents>
                  <Component id="RR1_RP1_M1_C1" name="r" numberOfBonds="1"/>
                  <Component id="RR1_RP1_M1_C2" name="t" state="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
              <Molecule id="RR1_RP1_M2" name="P">
                <ListOfComponents>
                  <Component id="RR1_RP1_M2_C1" name="l" numberOfBonds="1"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
            <ListOfBonds>
              <Bond id="RR1_RP1_B1" site1="RR1_RP1_M1_C1" site2="RR1_RP1_M2_C1"/>
            </ListOfBonds>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="P">
                <ListOfComponents>
                  <Component id="RR1_PP1_M1_C1" name="r" numberOfBonds="0"/>
                  <Component id="RR1_PP1_M1_C2" name="t" state="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ProductPattern>
          <ProductPattern id="RR1_PP2">
            <ListOfMolecules>
              <Molecule id="RR1_PP2_M1" name="P">
                <ListOfComponents>
                  <Component id="RR1_PP2_M1_C1" name="l" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="kbrk"/></ListOfRateConstants>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP1_M1_C2" targetID="RR1_PP1_M1_C2"/>
          <MapItem sourceID="RR1_RP1_M2" targetID="RR1_PP2_M1"/>
          <MapItem sourceID="RR1_RP1_M2_C1" targetID="RR1_PP2_M1_C1"/>
        </Map>
        <ListOfOperations>
          <DeleteBond site1="RR1_RP1_M1_C1" site2="RR1_RP1_M2_C1"/>
        </ListOfOperations>
      </ReactionRule>
      <ReactionRule id="RR2" name="phos" symmetry_factor="1">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR2_RP1">
            <ListOfMolecules>
              <Molecule id="RR2_RP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR2_RP1_M1_C1" name="s" state="U" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
          <ReactantPattern id="RR2_RP2">
            <ListOfMolecules>
              <Molecule id="RR2_RP2_M1" name="B"/>
            </ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR2_PP1">
            <ListOfMolecules>
              <Molecule id="RR2_PP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR2_PP1_M1_C1" name="s" state="P" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ProductPattern>
          <ProductPattern id="RR2_PP2">
            <ListOfMolecules>
              <Molecule id="RR2_PP2_M1" name="B"/>
            </ListOfMolecules>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR2_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="kphos"/></ListOfRateConstants>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR2_RP1_M1" targetID="RR2_PP1_M1"/>
          <MapItem sourceID="RR2_RP1_M1_C1" targetID="RR2_PP1_M1_C1"/>
          <MapItem sourceID="RR2_RP2_M1" targetID="RR2_PP2_M1"/>
        </Map>
        <ListOfOperations>
          <StateChange site="RR2_RP1_M1_C1" finalState="P"/>
        </ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="AP" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A">
                <ListOfComponents>
                  <Component id="O1_P1_M1_C1" name="s" state="P" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
        xmlPath = os.path.join(mfolder, "issue116_distant_split.xml")
        outputPath = os.path.join(mfolder, "issue116_distant_split_nf.gdat")
        with open(xmlPath, "w") as f:
            f.write(xml_content)
        phos_count = 0
        for seed in range(1, 21):
            self._run_nfsim_xml(xmlPath, outputPath, f"-sim 10 -oSteps 1 -seed {seed} -rm")
            rows = np.atleast_2d(np.loadtxt(outputPath, comments="#"))
            if rows[-1][1] >= 1.0:
                phos_count += 1
        self.assertEqual(phos_count, 20, f"Expected A phosphorylated in 20/20 seeds, got {phos_count}/20")

    def test_rulemonkey_homodimer_deflation_and_nary(self):
        # Homodimer A(b) + A(b) -> A(b!1).A(b!1) with 1 monomer must have propensity 0
        # (analytic self-pair deflation) and 0 null events; with 2 monomers it dimerizes
        # cleanly without self-pair null events.
        xml_homodimer = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="rm_homodimer">
    <ListOfParameters>
      <Parameter id="kon" type="Constant" value="1.0"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A">
        <ListOfComponentTypes><ComponentType id="b"/></ListOfComponentTypes>
      </MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="1" name="A(b)">
        <ListOfMolecules>
          <Molecule id="S1_M1" name="A">
            <ListOfComponents><Component id="S1_M1_C1" name="b" numberOfBonds="0"/></ListOfComponents>
          </Molecule>
        </ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="dimer" symmetry_factor="0.5">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules>
              <Molecule id="RR1_RP1_M1" name="A">
                <ListOfComponents><Component id="RR1_RP1_M1_C1" name="b" numberOfBonds="0"/></ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
          <ReactantPattern id="RR1_RP2">
            <ListOfMolecules>
              <Molecule id="RR1_RP2_M1" name="A">
                <ListOfComponents><Component id="RR1_RP2_M1_C1" name="b" numberOfBonds="0"/></ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="A">
                <ListOfComponents><Component id="RR1_PP1_M1_C1" name="b" numberOfBonds="1"/></ListOfComponents>
              </Molecule>
              <Molecule id="RR1_PP1_M2" name="A">
                <ListOfComponents><Component id="RR1_PP1_M2_C1" name="b" numberOfBonds="1"/></ListOfComponents>
              </Molecule>
            </ListOfMolecules>
            <ListOfBonds><Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C1" site2="RR1_PP1_M2_C1"/></ListOfBonds>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="kon"/></ListOfRateConstants>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP2_M1" targetID="RR1_PP1_M2"/>
          <MapItem sourceID="RR1_RP2_M1_C1" targetID="RR1_PP1_M2_C1"/>
        </Map>
        <ListOfOperations>
          <AddBond site1="RR1_RP1_M1_C1" site2="RR1_RP2_M1_C1"/>
        </ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Afree" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A">
                <ListOfComponents><Component id="O1_P1_M1_C1" name="b" numberOfBonds="0"/></ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
        xmlPath = os.path.join(mfolder, "rm_homodimer.xml")
        outputPath = os.path.join(mfolder, "rm_homodimer_nf.gdat")
        with open(xmlPath, "w") as f:
            f.write(xml_homodimer)
        proc = subprocess.run(
            [nfsimPath, "-xml", xmlPath, "-o", outputPath, "-sim", "10", "-oSteps", "1", "-seed", "1", "-rm"],
            capture_output=True, text=True
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        rows = np.atleast_2d(np.loadtxt(outputPath, comments="#"))
        self.assertEqual(rows[-1][1], 1.0)
        self.assertIn("Null events: 0", proc.stdout)

    def test_rulemonkey_multisite_homodimer(self):
        # Multi-site homodimer A(b,b) + A(b,b) -> A(b!1,b).A(b!1,b) (symmetry_factor=0.5).
        # Each free A(b,b) has 2 mappings in each reactant list, so the O(1) n*(n-1)
        # fast path must NOT be taken:
        #  - With 1 free A(b,b), valid distinct-molecule pairs = 2*2 - 2*2 = 0
        #    (no reaction and 0 null events).
        #  - With 2 free A(b,b) and kon=1.0, valid pairs = 4*4 - (2*2 + 2*2) = 8,
        #    so exact propensity is 0.5 * 1.0 * 8 = 4.0 (not 0.5 * 4 * 3 = 6.0).
        def make_xml(count):
            return f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="rm_multisite_homodimer">
    <ListOfParameters>
      <Parameter id="kon" type="Constant" value="1.0"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A">
        <ListOfComponentTypes>
          <ComponentType id="b"/>
          <ComponentType id="b"/>
        </ListOfComponentTypes>
      </MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="{count}" name="A(b,b)">
        <ListOfMolecules>
          <Molecule id="S1_M1" name="A">
            <ListOfComponents>
              <Component id="S1_M1_C1" name="b" numberOfBonds="0"/>
              <Component id="S1_M1_C2" name="b" numberOfBonds="0"/>
            </ListOfComponents>
          </Molecule>
        </ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="dimer_bb" symmetry_factor="0.5">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules>
              <Molecule id="RR1_RP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_RP1_M1_C1" name="b" numberOfBonds="0"/>
                  <Component id="RR1_RP1_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
          <ReactantPattern id="RR1_RP2">
            <ListOfMolecules>
              <Molecule id="RR1_RP2_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_RP2_M1_C1" name="b" numberOfBonds="0"/>
                  <Component id="RR1_RP2_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_PP1_M1_C1" name="b" numberOfBonds="1"/>
                  <Component id="RR1_PP1_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
              <Molecule id="RR1_PP1_M2" name="A">
                <ListOfComponents>
                  <Component id="RR1_PP1_M2_C1" name="b" numberOfBonds="1"/>
                  <Component id="RR1_PP1_M2_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
            <ListOfBonds>
              <Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C1" site2="RR1_PP1_M2_C1"/>
            </ListOfBonds>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="kon"/></ListOfRateConstants>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP1_M1_C2" targetID="RR1_PP1_M1_C2"/>
          <MapItem sourceID="RR1_RP2_M1" targetID="RR1_PP1_M2"/>
          <MapItem sourceID="RR1_RP2_M1_C1" targetID="RR1_PP1_M2_C1"/>
          <MapItem sourceID="RR1_RP2_M1_C2" targetID="RR1_PP1_M2_C2"/>
        </Map>
        <ListOfOperations>
          <AddBond site1="RR1_RP1_M1_C1" site2="RR1_RP2_M1_C1"/>
        </ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Afree" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A">
                <ListOfComponents>
                  <Component id="O1_P1_M1_C1" name="b" numberOfBonds="0"/>
                  <Component id="O1_P1_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
        # 1 free A(b,b): propensity must be 0 (no dimerization, 0 null events).
        xml1 = os.path.join(mfolder, "rm_multisite_homodimer_1.xml")
        out1 = os.path.join(mfolder, "rm_multisite_homodimer_1_nf.gdat")
        with open(xml1, "w") as f:
            f.write(make_xml(1))
        proc1 = subprocess.run(
            [nfsimPath, "-xml", xml1, "-o", out1, "-sim", "10", "-oSteps", "1", "-seed", "1", "-rm", "-cb"],
            capture_output=True, text=True
        )
        self.assertEqual(proc1.returncode, 0, proc1.stderr)
        rows1 = np.atleast_2d(np.loadtxt(out1, comments="#"))
        self.assertGreater(rows1[-1][1], 0.0)
        self.assertIn("Null events: 0", proc1.stdout)

        # 2 free A(b,b): exact first-dimerization propensity is a = 4.0 (not 6.0).
        # At t = 0.25, P(dimerized) = 1 - exp(-1.0) ~= 0.6321 (vs 1 - exp(-1.5) ~= 0.7769).
        xml2 = os.path.join(mfolder, "rm_multisite_homodimer_2.xml")
        out2 = os.path.join(mfolder, "rm_multisite_homodimer_2_nf.gdat")
        with open(xml2, "w") as f:
            f.write(make_xml(2))
        n_trials = 300
        dimerized = 0
        for seed in range(1, n_trials + 1):
            self._run_nfsim_xml(xml2, out2, f"-sim 0.25 -oSteps 1 -seed {seed} -rm -cb")
            rows2 = np.atleast_2d(np.loadtxt(out2, comments="#"))
            if rows2[-1][1] == 0.0:
                dimerized += 1
        frac = dimerized / float(n_trials)
        expected = 1.0 - np.exp(-1.0)
        se = np.sqrt(expected * (1.0 - expected) / n_trials)
        self.assertLess(
            abs(frac - expected), 4.0 * se,
            f"Multi-site homodimer dimerization fraction {frac:.3f} disagrees with "
            f"exact propensity a=4 (expected {expected:.3f} +/- {4.0*se:.3f})"
        )

    def test_rulemonkey_asymmetric_reactants_with_symmetry_factor(self):
        # Asymmetric reactants with product symmetry (symmetry_factor < 1.0):
        # A(x~0,b) + A(x~1,b) -> A(x~1,b!1).A(x~1,b!1).
        # With 1 A(x~0,b) and 1 A(x~1,b), size0 == size1 == 1, yet the two reactant
        # sets are disjoint so valid pairs = 1*1 - 0 = 1 (NOT 1*(1-1) = 0).
        xml_asym = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3" level="3" version="1">
  <model id="rm_asym_sym_factor">
    <ListOfParameters>
      <Parameter id="kon" type="Constant" value="1.0"/>
    </ListOfParameters>
    <ListOfMoleculeTypes>
      <MoleculeType id="A">
        <ListOfComponentTypes>
          <ComponentType id="x">
            <ListOfAllowedStates>
              <AllowedState id="0"/>
              <AllowedState id="1"/>
            </ListOfAllowedStates>
          </ComponentType>
          <ComponentType id="b"/>
        </ListOfComponentTypes>
      </MoleculeType>
    </ListOfMoleculeTypes>
    <ListOfCompartments/>
    <ListOfSpecies>
      <Species id="S1" concentration="1" name="A(x~0,b)">
        <ListOfMolecules>
          <Molecule id="S1_M1" name="A">
            <ListOfComponents>
              <Component id="S1_M1_C1" name="x" state="0" numberOfBonds="0"/>
              <Component id="S1_M1_C2" name="b" numberOfBonds="0"/>
            </ListOfComponents>
          </Molecule>
        </ListOfMolecules>
      </Species>
      <Species id="S2" concentration="1" name="A(x~1,b)">
        <ListOfMolecules>
          <Molecule id="S2_M1" name="A">
            <ListOfComponents>
              <Component id="S2_M1_C1" name="x" state="1" numberOfBonds="0"/>
              <Component id="S2_M1_C2" name="b" numberOfBonds="0"/>
            </ListOfComponents>
          </Molecule>
        </ListOfMolecules>
      </Species>
    </ListOfSpecies>
    <ListOfReactionRules>
      <ReactionRule id="RR1" name="asym_dimer" symmetry_factor="0.5">
        <ListOfReactantPatterns>
          <ReactantPattern id="RR1_RP1">
            <ListOfMolecules>
              <Molecule id="RR1_RP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_RP1_M1_C1" name="x" state="0" numberOfBonds="0"/>
                  <Component id="RR1_RP1_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
          <ReactantPattern id="RR1_RP2">
            <ListOfMolecules>
              <Molecule id="RR1_RP2_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_RP2_M1_C1" name="x" state="1" numberOfBonds="0"/>
                  <Component id="RR1_RP2_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </ReactantPattern>
        </ListOfReactantPatterns>
        <ListOfProductPatterns>
          <ProductPattern id="RR1_PP1">
            <ListOfMolecules>
              <Molecule id="RR1_PP1_M1" name="A">
                <ListOfComponents>
                  <Component id="RR1_PP1_M1_C1" name="x" state="1" numberOfBonds="0"/>
                  <Component id="RR1_PP1_M1_C2" name="b" numberOfBonds="1"/>
                </ListOfComponents>
              </Molecule>
              <Molecule id="RR1_PP1_M2" name="A">
                <ListOfComponents>
                  <Component id="RR1_PP1_M2_C1" name="x" state="1" numberOfBonds="0"/>
                  <Component id="RR1_PP1_M2_C2" name="b" numberOfBonds="1"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
            <ListOfBonds>
              <Bond id="RR1_PP1_B1" site1="RR1_PP1_M1_C2" site2="RR1_PP1_M2_C2"/>
            </ListOfBonds>
          </ProductPattern>
        </ListOfProductPatterns>
        <RateLaw id="RR1_RateLaw" type="Ele" totalrate="0">
          <ListOfRateConstants><RateConstant value="kon"/></ListOfRateConstants>
        </RateLaw>
        <Map>
          <MapItem sourceID="RR1_RP1_M1" targetID="RR1_PP1_M1"/>
          <MapItem sourceID="RR1_RP1_M1_C1" targetID="RR1_PP1_M1_C1"/>
          <MapItem sourceID="RR1_RP1_M1_C2" targetID="RR1_PP1_M1_C2"/>
          <MapItem sourceID="RR1_RP2_M1" targetID="RR1_PP1_M2"/>
          <MapItem sourceID="RR1_RP2_M1_C1" targetID="RR1_PP1_M2_C1"/>
          <MapItem sourceID="RR1_RP2_M1_C2" targetID="RR1_PP1_M2_C2"/>
        </Map>
        <ListOfOperations>
          <StateChange site="RR1_RP1_M1_C1" finalState="1"/>
          <AddBond site1="RR1_RP1_M1_C2" site2="RR1_RP2_M1_C2"/>
        </ListOfOperations>
      </ReactionRule>
    </ListOfReactionRules>
    <ListOfObservables>
      <Observable id="O1" name="Afree0" type="Molecules">
        <ListOfPatterns>
          <Pattern id="O1_P1">
            <ListOfMolecules>
              <Molecule id="O1_P1_M1" name="A">
                <ListOfComponents>
                  <Component id="O1_P1_M1_C1" name="x" state="0" numberOfBonds="0"/>
                  <Component id="O1_P1_M1_C2" name="b" numberOfBonds="0"/>
                </ListOfComponents>
              </Molecule>
            </ListOfMolecules>
          </Pattern>
        </ListOfPatterns>
      </Observable>
    </ListOfObservables>
    <ListOfFunctions/>
  </model>
</sbml>
"""
        xmlPath = os.path.join(mfolder, "rm_asym_sym_factor.xml")
        outPath = os.path.join(mfolder, "rm_asym_sym_factor_nf.gdat")
        with open(xmlPath, "w") as f:
            f.write(xml_asym)
        fired = 0
        for seed in range(1, 21):
            proc = subprocess.run(
                [nfsimPath, "-xml", xmlPath, "-o", outPath, "-sim", "20", "-oSteps", "1", "-seed", str(seed), "-rm"],
                capture_output=True, text=True
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("Null events: 0", proc.stdout)
            rows = np.atleast_2d(np.loadtxt(outPath, comments="#"))
            if rows[-1][1] == 0.0:
                fired += 1
        self.assertEqual(fired, 20, f"Expected asymmetric dimerization to fire in 20/20 seeds, got {fired}/20")

    def test_invalid_symmetry_factor_throws(self):
        # We need an xml with an invalid symmetry_factor attribute.
        # We can create a simple model xml and manually add symmetry_factor="0" to a ReactionRule.
        xml_content = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version3" level="2" version="3">
<model id="test_sym_factor">
  <ListOfParameters>
    <Parameter id="k" value="1.0"/>
  </ListOfParameters>
  <ListOfMoleculeTypes>
    <MoleculeType id="A">
      <ListOfComponentTypes>
        <ComponentType id="b"/>
      </ListOfComponentTypes>
    </MoleculeType>
  </ListOfMoleculeTypes>
  <ListOfSpecies>
    <Species id="S1" concentration="100">
      <ListOfMolecules>
        <Molecule id="M1" name="A">
          <ListOfComponents>
            <Component id="C1" name="b" numberOfBonds="0"/>
          </ListOfComponents>
        </Molecule>
      </ListOfMolecules>
    </Species>
  </ListOfSpecies>
  <ListOfReactionRules>
    <ReactionRule id="R1" symmetry_factor="0.0">
      <ListOfReactantPatterns>
        <ReactantPattern id="RP1">
          <ListOfMolecules>
            <Molecule id="M1" name="A">
              <ListOfComponents>
                <Component id="C1" name="b" numberOfBonds="0"/>
              </ListOfComponents>
            </Molecule>
          </ListOfMolecules>
        </ReactantPattern>
      </ListOfReactantPatterns>
      <ListOfProductPatterns>
        <ProductPattern id="PP1">
          <ListOfMolecules>
            <Molecule id="M2" name="A">
              <ListOfComponents>
                <Component id="C2" name="b" numberOfBonds="0"/>
              </ListOfComponents>
            </Molecule>
          </ListOfMolecules>
        </ProductPattern>
      </ListOfProductPatterns>
      <RateLaw id="RL1" type="Ele">
        <ListOfRateConstants>
          <RateConstant value="k"/>
        </ListOfRateConstants>
      </RateLaw>
    </ReactionRule>
  </ListOfReactionRules>
  <ListOfObservables>
    <Observable id="O1" name="A" type="Molecules">
      <ListOfPatterns>
        <Pattern id="P1">
          <ListOfMolecules>
            <Molecule id="M1" name="A">
              <ListOfComponents>
                <Component id="C1" name="b" numberOfBonds="0"/>
              </ListOfComponents>
            </Molecule>
          </ListOfMolecules>
        </Pattern>
      </ListOfPatterns>
    </Observable>
  </ListOfObservables>
</model>
</sbml>
"""
        with open("test_sym_factor.xml", "w") as f:
            f.write(xml_content)

        # We just need to run NFsim on this xml and verify it exits with the correct message/code.
        process = subprocess.Popen(
            [nfsimPath, "-xml", "test_sym_factor.xml"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        out, err = process.communicate()

        # The expected behavior: exit(1) and a cerr message
        # "Error!! Symmetry Factor for ReactionRule R1 was not set properly.  quitting."
        self.assertIn(
            b"Error!! Symmetry Factor for ReactionRule R1 was not set properly.  quitting.",
            err,
        )
        self.assertEqual(process.returncode, 1)

        # Cleanup
        if os.path.exists("test_sym_factor.xml"):
            os.remove("test_sym_factor.xml")


if __name__ == "__main__":
    suite = unittest.TestSuite()
    if len(sys.argv) > 1:
        os.chdir(sys.argv[1])
    testFolder = mfolder
    tests = getTests(testFolder)
    for index in tests:
        suite.addTest(
            ParametrizedTestCase.parametrize(
                TestNFSimFile,
                param={"num": index, "odir": mfolder, "iterations": nIterations},
            )
        )

    # Add targeted model checks to improve coverage for historically unstable cases.
    for modelNum, cfg in targetedTests.items():
        if modelNum in tests:
            suite.addTest(
                ParametrizedTestCase.parametrize(
                    TestNFSimFile,
                    param={
                        "num": modelNum,
                        "odir": mfolder,
                        "iterations": cfg.get("iterations", nIterations),
                        "seed_offset": cfg.get("seed_offset", 0),
                        "tol": cfg.get("tol", 0.35),
                        "tag": "targeted",
                    },
                )
            )

    suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestIssueRegressions))

    result = unittest.TextTestRunner(verbosity=1).run(suite)

    ret = list(result.failures) == [] and list(result.errors) == []
    ret = 0 if ret else 1
    if ret > 0:
        sys.exit("Validation return an error code")
    else:
        sys.exit()
