"""Independent reporting checks on fixed toy outcomes. No model fits or simulations."""
import ast
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import shutil
import subprocess
import unittest
from unittest import mock

SPEC=importlib.util.spec_from_file_location("report",Path(__file__).with_name("v3_publication_summary.py"))
r=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(r)
np=r.np;pd=r.pd


class ReportingTests(unittest.TestCase):
    def test_report_entry_preserves_scientific_runner(self):
        spec=importlib.util.spec_from_file_location("entry",Path(__file__).with_name("v3_prepare_publication_entry.py"))
        entry=importlib.util.module_from_spec(spec);spec.loader.exec_module(entry)
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/"cluster").mkdir();scientific=root/"cluster/v3_h_score.py"
            scientific.write_text("# sealed scientific runner\n")
            batch='source cluster/env.sh\nconda activate "$PWD/.envs/cluster-main"\npython -B cluster/v3_h_score.py "${1:?stage}"\n'
            with contextlib.redirect_stdout(io.StringIO()):p=entry.prepare(root,batch_script=batch)
            self.assertEqual(scientific.read_text(),"# sealed scientific runner\n")
            self.assertTrue(json.loads((p/"audit.json").read_text())["scientific_files_unchanged"])
            env=dict(r.os.environ,REPORT_ENTRY_VERIFY_ONLY="1")
            result=subprocess.run([r.sys.executable,str(p/"cluster/v3_h_score.py"),"summary"],env=env,capture_output=True,text=True,check=True)
            self.assertTrue(json.loads(result.stdout)["no_report_executed"])
            bad=subprocess.run([r.sys.executable,str(p/"cluster/v3_h_score.py"),"calibration"],env=env,capture_output=True)
            self.assertNotEqual(bad.returncode,0)

    def test_H_factor_grid_and_version_independence(self):
        grid=pd.DataFrame(r.h_strata())
        # Only the comparable registered strata 0-53 (continuous, 20 donors), same order as the shared scenarios.
        self.assertEqual(len(grid),54);self.assertEqual(grid.stratum_index.tolist(),list(range(54)))
        self.assertTrue(((grid.design=="continuous")&(grid.donors==20)).all())
        self.assertEqual(list(zip(grid.coverage,grid.generator)),[(c,g) for c in (3,10,30) for g in r.GENERATORS])
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            ex.hreg=dict(revision_hash="fresh",base_source="base");ex.hgate=dict(status="failed")
            prov=dict(revision_hash="fresh",base_source="base",revision="H-score")
            row=dict(gene_id="g",pvalue=.001,status="requires_H_score_calibration",diagnostics=dict(route="donor_score_bootstrap",
                     test=dict(draws=99999,exceedances=99,p_floor=1e-5,monte_carlo_interval=[.0008,.0012])))
            x=ex.normalize(row,r.H_SCORE,prov,root/"x")
            self.assertTrue(x["usable_p"]);self.assertEqual(x["gate_status"],"failed")
            self.assertEqual(x["exceedances"],99);self.assertEqual(x["stopping"],"fixed_B")
            self.assertEqual(x["mc_tail_low"],.0008);self.assertEqual(x["p_floor"],1e-5)
            prov["revision_hash"]="old"
            self.assertFalse(ex.normalize(row,r.H_SCORE,prov,root/"x")["usable_p"])
            self.assertIn(r.H_SCORE,r.active_methods(ex));self.assertNotIn("H",r.active_methods(ex))

    def test_H_fresh_validation_reporting(self):
        specs=[dict(stratum_index=0,coverage=3,generator="DAESC_BB",design="continuous",donors=20),
               dict(stratum_index=53,coverage=30,generator="capture_confounded",design="continuous",donors=20)]
        with tempfile.TemporaryDirectory() as tmp,mock.patch.object(r,"h_strata",return_value=specs):
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication",bootstrap=40)
            ex.hreg=dict(revision_hash="fresh",base_source="base",revision="H-score");ex.hgate=dict(status="failed")
            for spec in specs:
                folder=root/"simulations/results/v3_H_score/confirmation"/f"stratum_{spec['stratum_index']:03d}";folder.mkdir(parents=True)
                for chunk in range(100):
                    rows=[]
                    for f in (2*chunk,2*chunk+1):
                     for k in range(13):
                        truth=0. if spec["generator"]=="capture_confounded" or k<10 else (.25,.5,.8)[k-10]
                        bad=spec["stratum_index"]==0 and f==0 and k==0
                        row=dict(gene_id=f"family_{f}_feature_{k}",family=f,truth_effect=truth,
                            pvalue=None if bad else .2 if truth==0 else .001,seconds=1,status="unavailable" if bad else "requires_H_score_calibration",
                            diagnostics=dict(error="TimeoutError: 180 seconds" if bad else "",route="donor_score_bootstrap",test=dict(draws=9999)))
                        row.update({key:spec[key] for key in ("coverage","generator","design","donors")});rows.append(row)
                    prov=dict(revision_hash="fresh",base_source="base",revision="H-score",maximum=9999)
                    (folder/f"chunk_{chunk:04d}.json").write_text(json.dumps(dict(provenance=prov,rows=rows)))
            with contextlib.redirect_stdout(io.StringIO()):r.h_score_report(ex)
            cal=pd.read_parquet(ex.out/"H_score/calibration/scenario_metrics.parquet")
            fdr=cal[(cal.stratum_index==0)&cal.alpha.eq(.05)&cal.metric.eq("fdr")]
            self.assertEqual(fdr.loc[fdr.invalid_policy.eq("invalid_as_nonrejection"),"estimate"].iloc[0],0)
            self.assertGreater(fdr.loc[fdr.invalid_policy.eq("invalid_null_as_rejection_gate"),"estimate"].iloc[0],0)
            raw=pd.read_parquet(ex.out/"H_score/simulation/rows/stratum_000.parquet")
            self.assertEqual(len(raw),2600);self.assertTrue(raw.gate_status.eq("failed").all())
            self.assertTrue(raw.present.all());self.assertIn("observed_fit_timeout",set(raw.failure_type))
            self.assertTrue(raw.simulation_namespace.eq("H_score_confirmation_seed20261104").all())
            self.assertFalse((ex.out/"H_score/power/marginal_comparisons.parquet").exists())

    def test_shared_count_H_occupies_H_slot_and_pairs(self):
        # H_score_v1 must be read from the shared-count run (identical seed-20261102 inputs), never legacy H.
        gens=("DAESC_BB","H","variance_only","capture_confounded")
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(r,"MODELS",("A","H")),mock.patch.object(r,"VARIANTS",("airpart_day",)),mock.patch.object(r,"METHODS",("A","H","airpart_day")),mock.patch.object(r,"GENERATORS",gens):
            root=Path(tmp);cal=root/"simulations/results/v3_calibration/confirmation"
            hprov=dict(revision_hash="fresh",base_source="base",revision="H-score",input_namespace="legacy_confirmation_seed20261102")
            for c in (3,10,30):
             for gen in gens:
              folders={"A":cal/"permutation/analytic/A","airpart_day":cal/"baselines/airpart_day",
                       "legacy":cal/"permutation/analytic/H","shared":root/r.H_SHARED}
              for label,base in folders.items():
                folder=base/f"coverage_{c}"/gen;folder.mkdir(parents=True)
                rows=[]
                for family in range(200):
                 for k in range(13):
                  truth=0. if gen in ("variance_only","capture_confounded") or k<10 else (.25,.5,.8)[k-10]
                  # Legacy H would have zero power; shared H detects every alternative.
                  alt_p=.9 if label in ("legacy","airpart_day") else .0001
                  rows.append(dict(gene_id=f"family_{family}_feature_{k}",family=family,truth_effect=truth,coverage=c,generator=gen,
                      pvalue=.2 if truth==0 else alt_p,status="fixed_toy",seconds=1))
                prov=hprov if label=="shared" else {}
                (folder/"chunk_0000.json").write_text(json.dumps(dict(provenance=prov,rows=rows)))
            ex=r.Exporter(root,root/"benchmarks/results/v3_publication",bootstrap=40)
            ex.gate={"models":[]};ex.hreg=dict(revision_hash="fresh",base_source="base",revision="H-score");ex.hgate=dict(status="incomplete")
            with contextlib.redirect_stdout(io.StringIO()):r.simulation_report(ex)
            raw=pd.read_parquet(ex.out/"simulation/rows/coverage_3_DAESC_BB.parquet")
            self.assertEqual(set(raw.method),{"A",r.H_SCORE,"airpart_day"});self.assertNotIn("H",set(raw.method))
            h=raw[raw.method.eq(r.H_SCORE)]
            self.assertTrue(h.usable_p.all());self.assertTrue(h.source_path.str.startswith(r.H_SHARED).all())
            self.assertTrue(h.simulation_namespace.eq("legacy_confirmation_seed20261102").all())
            power=pd.read_parquet(ex.out/"power/scenario_metrics.parquet")
            hp=power[power.method.eq(r.H_SCORE)&power.metric.eq("nominal")]
            self.assertTrue((hp.estimate==1).all())
            paired=pd.read_parquet(ex.out/"power/paired_differences.parquet")
            vs=paired[paired.method.eq(r.H_SCORE)&paired.comparator.eq("airpart_day")&paired.metric.eq("nominal")&paired.effect_size.eq("all")]
            self.assertTrue(len(vs));self.assertTrue(np.allclose(vs.estimate,1))
            self.assertTrue(np.allclose(paired[paired.method.eq(r.H_SCORE)&paired.comparator.eq("A")].estimate,0))
            ranks=pd.read_parquet(ex.out/"calibration/rankings.parquet")
            self.assertIn(r.H_SCORE,set(ranks.method));self.assertNotIn("H",set(ranks.method))

    def test_native_saved_outputs_only(self):
        rscript=r.CODE_ROOT/".envs/cluster-main/bin/Rscript"
        cmd=str(rscript) if rscript.exists() else shutil.which("Rscript")
        if not cmd:self.skipTest("Rscript unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            paths=[root/"benchmarks/results/cuomo_pseudotime/baselines/daesc_mix_linear/native/daesc_mix_linear/chunk_0000.rds",
                   root/"benchmarks/results/cuomo_day0_day3/all/daesc_mix.rds",
                   root/"simulations/results/v3_calibration/confirmation/baselines/daesc_mix_linear/coverage_3/DAESC_BB/native/family_0/daesc_mix_linear/chunk_0000.rds"]
            for p in paths:p.parent.mkdir(parents=True,exist_ok=True)
            code='n<-list(b=c(x0=0,x1=.2),sigma2=.3,phi=.1,p=c(.8,.2),llkl=10,llkl.null=5,p.value=pchisq(10,df=1,lower.tail=FALSE),note="Converged",note.null="Converged");row<-list(gene_id="family_0_feature_10",pvalue=n$p.value,native=n);'
            code+='saveRDS(list(rows=list(row)),'+json.dumps(str(paths[0]))+');'
            code+='saveRDS(list(results=list(row)),'+json.dumps(str(paths[1]))+');'
            code+='saveRDS(list(rows=list(row)),'+json.dumps(str(paths[2]))+')'
            orphan=paths[0].parent/"gene_orphan.rds"
            code+='; row$gene_id<-"orphan"; saveRDS(list(provenance=list(input_md5="input",source_md5="source"),row=row),'+json.dumps(str(orphan))+')'
            subprocess.run([cmd,"-e",code],check=True,capture_output=True)
            dest=root/"native.csv"
            subprocess.run([cmd,str(r.CODE_ROOT/"cluster/v3_report_native.R"),str(root),str(dest)],check=True,capture_output=True)
            df=pd.read_csv(dest);self.assertEqual(set(df.benchmark),{"pseudotime","day0_day3"})
            self.assertTrue(np.allclose(df.loc[(df.parameter=="b")&(df.component=="x1"),"value"],.2))
            outcome=pd.read_csv(str(dest)+".outcomes.csv")
            rescued=outcome[outcome.orphan_gene_checkpoint.eq(True)]
            self.assertEqual(rescued.gene_id.tolist(),["orphan"])
            self.assertEqual(rescued.input_md5.tolist(),["input"])
            dest2=root/"sim.csv"
            subprocess.run([cmd,str(r.CODE_ROOT/"cluster/v3_report_sim_native.R"),str(root),str(dest2)],check=True,capture_output=True)
            sim=pd.read_csv(dest2);self.assertEqual(len(sim),1)
            self.assertEqual(sim.reference_df.iloc[0],1);self.assertEqual(sim.lr.iloc[0],10)
            self.assertAlmostEqual(sim.native_p.iloc[0],sim.p_from_lr.iloc[0])

    def test_bh_missing_frozen_denominator_and_by(self):
        p=[.01,.04,np.nan,.2]
        np.testing.assert_allclose(r.adjust(p),[.04,.08,1,.26666666666666666])
        np.testing.assert_allclose(r.adjust(p,True),np.minimum(r.adjust(p)*sum(1/np.arange(1,5)),1))

    def test_gate_does_not_filter_numeric_outcome(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            row=dict(gene_id="gene",pvalue=.001,status="requires_calibration",effect=-3)
            ex.gate={"models":{"A":"pass"}};a=ex.normalize(row,"A",{},root/"input")
            ex.gate={"models":{"A":"untested_or_failed"}};b=ex.normalize(row,"A",{},root/"input")
            self.assertTrue(a["usable_p"] and b["usable_p"])
            self.assertEqual(a["pvalue"],b["pvalue"])
            self.assertNotEqual(a["gate_status"],b["gate_status"])

    def test_fast_jo_separate_revision_pins(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            ex.reg=dict(source="base",protocol="registered");ex.jo=dict(source="fast",protocol="amendment")
            row=dict(gene_id="g",pvalue=.1,status="requires_calibration")
            prov=dict(source="base",protocol="registered",fast_source="fast",fast_protocol="amendment")
            self.assertTrue(ex.normalize(row,"J",prov,root/"x")["usable_p"])
            prov["fast_source"]="superseded"
            self.assertFalse(ex.normalize(row,"J",prov,root/"x")["usable_p"])

    def test_tie_conservative_size_cutoff(self):
        self.assertEqual(r.empirical_cutoff([0.]*100),0.)
        self.assertEqual(r.empirical_cutoff([1.]*100),1.)
        p=np.arange(100)/100;t=r.empirical_cutoff(p)
        self.assertEqual(np.sum(p<t),5)

    def test_roc_perfect_reversed_and_ties(self):
        fam=np.repeat(np.arange(4),2);truth=np.tile([False,True],4)
        for p,expected in ((np.tile([.9,.1],4),1.),(np.tile([.1,.9],4),0.),(np.full(8,.5),.5)):
            curve,metrics=r.roc_metrics(p,truth,fam)
            self.assertAlmostEqual(metrics[0]["estimate"],expected)
            self.assertGreaterEqual(len(curve),100)
        self.assertAlmostEqual(r.roc_metrics(np.tile([.9,.1],4),truth,fam)[1][1]["estimate"],.1)
        self.assertEqual(r.roc_metrics(np.ones(8),np.zeros(8,bool),fam),([],[]))

    def test_optional_stop_precision_not_fabricated(self):
        tree=ast.parse(Path(r.__file__).read_text())
        imported=[n.module or "" for n in ast.walk(tree) if isinstance(n,ast.ImportFrom)]
        self.assertFalse(any(s.startswith("methods.") for s in imported))
        self.assertNotIn("matplotlib",Path(r.__file__).read_text())
        commands=[n.value for n in ast.walk(tree) if isinstance(n,ast.Constant) and isinstance(n.value,str)]
        self.assertNotIn("sbatch",commands);self.assertNotIn("scancel",commands)
        self.assertNotIn("scontrol",commands)

    def test_missingness_and_native_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            clock=ex.normalize(dict(gene_id="g",pvalue=None,status="error",error="Clock unavailable"),"C",{},root/"x")
            self.assertEqual(clock["failure_type"],"clock_unavailable")
            native=ex.normalize(dict(gene_id="g",pvalue=.2,status="Update rejected"),"daesc_mix_linear",{},root/"x")
            self.assertTrue(native["usable_p"])

    def test_partition_csv_parquet_same(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            ex.table("calibration/test",[dict(method="A",pvalue=.3),dict(method="airpart_day",pvalue=None)],"fixture","fixture")
            a=pd.read_csv(ex.out/"calibration/test.csv");b=pd.read_parquet(ex.out/"calibration/test.parquet")
            self.assertEqual(len(a),len(b));self.assertEqual(a.method_class.tolist(),["new","existing"])
            self.assertTrue(a.pvalue.isna().equals(b.pvalue.isna()))

    def test_terminal_checkpoint_and_missing_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gate=root/"simulations/results/v3_calibration/confirmation/gate.json";gate.parent.mkdir(parents=True)
            gate.write_text("invalid optional gate")
            ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            folder=root/"results";folder.mkdir()
            row=dict(gene_id="g",pvalue=.1,status="requires_calibration")
            (folder/"gene_g.json").write_text(json.dumps(dict(provenance={},row=row)))
            (folder/"partial_g.json").write_text(json.dumps(dict(pvalue=.00001,draws=3)))
            saved=ex.chunks(folder,"A","real","pseudotime","full")
            self.assertEqual(len(saved),1);self.assertEqual(saved[0]["pvalue"],.1)
            self.assertTrue(saved[0]["terminal_checkpoint_recovered"])
            clean=ex.normalize(dict(gene_id="g",pvalue=.2,status="native",warnings=np.nan,error=np.nan),"daesc_bb_linear",{},folder)
            self.assertEqual(clean["warnings"],"");self.assertEqual(clean["error"],"")

    def test_fixed_family_reporting_integration(self):
        # Reduce the method/generator catalog only; keep all 200 registered family IDs.
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(r,"MODELS",("A",)),mock.patch.object(r,"VARIANTS",("airpart_day",)),mock.patch.object(r,"METHODS",("A","airpart_day")),mock.patch.object(r,"GENERATORS",("DAESC_BB","A","variance_only","capture_confounded")):
            root=Path(tmp);cal=root/"simulations/results/v3_calibration/confirmation"
            for c in (3,10,30):
             for gen in r.GENERATORS:
              for method in r.METHODS:
                folder=(cal/"permutation/analytic/A" if method=="A" else cal/"baselines/airpart_day")/f"coverage_{c}"/gen
                folder.mkdir(parents=True)
                rows=[]
                for family in range(200):
                 for k in range(13):
                  truth=0. if gen in ("variance_only","capture_confounded") or k<10 else (.25,.5,.8)[k-10]
                  rows.append(dict(gene_id=f"family_{family}_feature_{k}",family=family,truth_effect=truth,coverage=c,generator=gen,
                      pvalue=.2 if truth==0 else .0001,status="fixed_toy",seconds=1))
                (folder/"chunk_0000.json").write_text(json.dumps(dict(provenance={},rows=rows)))
            ex=r.Exporter(root,root/"benchmarks/results/v3_publication",bootstrap=40)
            ex.gate={"models":[]}
            with contextlib.redirect_stdout(io.StringIO()):r.simulation_report(ex)
            metrics=pd.read_parquet(ex.out/"power/scenario_metrics.parquet")
            self.assertTrue((metrics.estimate==1).all())
            calmetrics=pd.read_parquet(ex.out/"calibration/scenario_metrics.parquet")
            self.assertTrue((calmetrics.query("metric == 'type_i'").estimate==0).all())
            paired=pd.read_parquet(ex.out/"power/paired_differences.parquet")
            self.assertTrue(np.allclose(paired.estimate,0))
            raw=pd.read_parquet(ex.out/"simulation/rows/coverage_3_DAESC_BB.parquet")
            self.assertEqual(len(raw),5200);self.assertTrue(raw.present.all())

    def test_real_cohort_and_reliability_integration(self):
        # Fixed six-cell observations; writing fixture counts is not a fitted/simulated study.
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(r,"native_parameters",return_value=pd.DataFrame()):
            root=Path(tmp);ex=r.Exporter(root,root/"benchmarks/results/v3_publication")
            genes=pd.DataFrame(dict(gene_id=["g1","g2","g3"],snp_id=["1_1_A_C","1_2_A_C","1_3_A_C"],gene_name=["one","two","three"]))
            meta=pd.DataFrame(dict(cell_name=["c1","c2","c3","c4","c5","c6"],donor=["d1","d1","d2","d2","d3","d3"],
                day=["day0","day3"]*3,split=["training"]*4+["heldout"]*2,group=[0,1]*3,state=[0,.9,0,.9,0,.9],capture=[0.]*6))
            for benchmark in ("pseudotime","day0_day3"):
             for view in r.VIEWS:
                inp=r.frozen_tables(ex,benchmark,view);inp.mkdir(parents=True,exist_ok=True)
                genes.to_csv(inp/"genes.tsv",sep="\t",index=False);meta.to_csv(inp/"cells.tsv",sep="\t",index=False)
                np.savez(inp/"counts.npz",A=np.array([[1,2,3,4,5,6],[0,0,0,0,0,0],[1,1,1,1,1,1]]),D=np.full((3,6),10))
                if view=="heldout":pd.DataFrame(dict(gene_id=genes.gene_id,eligible=[True,False,False])).to_csv(inp/"eligibility.tsv",sep="\t",index=False)
                base=root/("benchmarks/results/cuomo_pseudotime" if benchmark=="pseudotime" else "benchmarks/results/cuomo_day0_day3_v3")
                if view!="full":base=base/"sensitivity"/view
                for m in r.METHODS:
                    if benchmark=="day0_day3" and m not in r.MODELS:continue
                    folder=base/("models" if m in r.MODELS else "baselines")/m;folder.mkdir(parents=True)
                    rr=[dict(gene_id=g,pvalue=.001 if g=="g1" else .9,effect=.4,seconds=1,status="toy",ncell=6,ndonor=3) for g in genes.gene_id]
                    if m=="H":
                        for z in rr:z.update(seconds=7,diagnostics=dict(null_seconds=5))
                    (folder/"chunk_0000.json").write_text(json.dumps(dict(provenance={},rows=rr)))
            with contextlib.redirect_stdout(io.StringIO()):
                r.real_report(ex);r.cohort_report(ex)
            rr=pd.read_parquet(ex.out/"reliability/summary.parquet")
            test=rr[(rr.method=="A")&rr.benchmark.eq("pseudotime")&rr.comparison.eq("training_to_heldout")]
            self.assertTrue((test.numerator==1).all());self.assertTrue((test.n_eligible==1).all())
            co=pd.read_parquet(ex.out/"cohort/summary.parquet")
            self.assertEqual(len(co),10);self.assertTrue((co.n_donors==3).all())
            tr=pd.read_parquet(ex.out/"cohort/donor_trajectories/pseudotime_full_0000.parquet")
            self.assertEqual(tr.total_sum.sum(),180)
            self.assertFalse(list(ex.out.rglob("*.png")));self.assertFalse(list(ex.out.rglob("*.pdf")))
            # End-to-end manifest/dictionary publication with fixed performance summaries.
            ranks=[];powers=[];aucs=[]
            for m in r.METHODS:
                ex.cal_records.extend([dict(method=m,alpha=.05,metric="type_i",invalid_policy="invalid_as_rejection_gate",estimate=.05),
                                       dict(method=m,alpha=.05,metric="fdr",invalid_policy="invalid_as_nonrejection_BH_p1",estimate=.04)])
                ranks.extend(dict(method=m,subset=s,coverage="all",scenarios_passed=0,scenarios_expected=54) for s in ("all","existing_and_stress","new_generators","leave_own_generator_out"))
                powers.extend(dict(method=m,subset="all",coverage="all",effect_size="all",metric=s,estimate=.5) for s in ("family_bh","nominal","size_adjusted_crossfit"))
                aucs.append(dict(method=m,metric="auc",invalid_policy="invalid_as_p1",estimate=.8))
            ex.table("calibration/rankings",ranks,"fixture","fixture")
            ex.table("power/aggregate_metrics",powers,"fixture","fixture")
            ex.table("power/auc",aucs,"fixture","fixture")
            with contextlib.redirect_stdout(io.StringIO()):r.finalize(ex)
            manifest=json.loads((ex.out/"manifest.json").read_text())
            self.assertTrue(manifest["collection_finished"]);self.assertFalse(manifest["gate_filters_collection"])
            self.assertEqual(manifest["new_model_fits"],0)
            self.assertTrue((ex.out/"data_dictionary.md").exists())
            # Repeat real collection with a superseding H revision and failed gate.
            ex.hreg=dict(revision_hash="fresh",base_source="base",revision="H-score");ex.hgate=dict(status="failed")
            import gzip
            for benchmark in ("pseudotime","day0_day3"):
             for view in r.VIEWS:
                base=root/("benchmarks/results/cuomo_pseudotime" if benchmark=="pseudotime" else "benchmarks/results/cuomo_day0_day3_v3")
                if view!="full":base=base/"sensitivity"/view
                # Legacy H outputs are deleted; only the archived reused observed-null cost remains.
                shutil.rmtree(base/"models/H")
                archive=root/"logs/v3/H_legacy_null_archive"/f"{benchmark}_{view}.json.gz";archive.parent.mkdir(parents=True,exist_ok=True)
                archive.write_bytes(gzip.compress(json.dumps(dict(genes={g:dict(null_seconds=5) for g in genes.gene_id})).encode()))
                folder=base/"models/H_score_v1";folder.mkdir(parents=True)
                rr=[dict(gene_id=g,pvalue=.001 if g=="g1" else .9,effect=None,seconds=1,status="requires_H_score_calibration",
                    diagnostics=dict(route="donor_score_bootstrap",observed_null_reused=True,null=dict(theta=[0,2,-1,.3],success=True),
                        test=dict(draws=99999,monte_carlo_interval=[.0008,.0012] if g=="g1" else [.89,.91]))) for g in genes.gene_id]
                (folder/"chunk_0000.json").write_text(json.dumps(dict(provenance=dict(revision_hash="fresh",base_source="base"),rows=rr)))
            art=root/"benchmarks/results/cuomo_pseudotime/artifacts/fold_1.json";art.parent.mkdir(parents=True)
            art.write_text(json.dumps(dict(dispersion=[0.,1.])))
            native_source=root/"methods/novel/v3/baseline_native.R";native_source.parent.mkdir(parents=True)
            native_source.write_text("# frozen native fixture\n")
            outer=root/"benchmarks/results/cuomo_pseudotime/baselines/daesc_mix_linear/chunk_0000.json"
            obj=json.loads(outer.read_text());obj["rows"]=obj["rows"][1:];outer.write_text(json.dumps(obj))
            ex.native_orphans=[dict(method="daesc_mix_linear",benchmark="pseudotime",view="full",gene_id="g1",pvalue=.0005,
                effect=.2,status="native recovered",seconds=1,source_path="native_orphan_fixture.rds",
                input_md5=r.md5_file(root/"benchmarks/results/cuomo_pseudotime/input/counts.npz"),source_md5=r.md5_file(native_source))]
            with contextlib.redirect_stdout(io.StringIO()):r.real_report(ex);r.h_nuisance_profiles(ex)
            raw=pd.read_parquet(ex.out/"real/rows/pseudotime_full.parquet")
            recovered=raw[(raw.method=="daesc_mix_linear")&(raw.gene_id=="g1")].iloc[0]
            self.assertEqual(recovered.pvalue,.0005);self.assertTrue(recovered.terminal_checkpoint_recovered)
            self.assertIn(r.H_SCORE,set(raw.method));self.assertNotIn("H",set(raw.method))
            hs=raw[raw.method==r.H_SCORE];self.assertTrue(hs.gate_status.eq("failed").all())
            self.assertEqual(int(hs.candidate.sum()),1)
            self.assertTrue(np.allclose(hs.seconds_including_saved_reused_null,6))
            self.assertFalse((ex.out/"historical/H_legacy_real").exists())
            profile=pd.read_parquet(ex.out/"H_score/real/nuisance_profiles/pseudotime_full.parquet")
            self.assertEqual(len(profile),303);self.assertAlmostEqual(profile.kappa.iloc[0],np.exp(2))
            ex.h_summary=[dict(method=r.H_SCORE,alpha=.05,metric=m,invalid_policy=pol,estimate=.04,
                generator="DAESC_BB",coverage=3,design="continuous",donors=20) for m,pol in
                [("type_i","invalid_as_rejection_gate"),("fdr","invalid_null_as_rejection_gate"),("fdr","invalid_as_nonrejection"),("joint_gate_scenario","registered")]]
            ex.table("H_score/power/aggregate_metrics",[dict(method=r.H_SCORE,profile="primary_continuous20",metric=m,effect_size="all",estimate=.5) for m in ("family_bh","nominal","size_adjusted_crossfit")],"fixture","fixture")
            ex.table("H_score/power/auc",[dict(method=r.H_SCORE,metric="auc",invalid_policy="invalid_as_p1",design="continuous",donors=20,estimate=.8)],"fixture","fixture")
            with contextlib.redirect_stdout(io.StringIO()):r.finalize(ex)
            final=pd.read_parquet(ex.out/"overview/method_comparison.parquet")
            self.assertTrue(final.loc[final.method.eq(r.H_SCORE),"method_active"].iloc[0])
            self.assertNotIn("H",set(final.method))
            self.assertEqual(final.loc[final.method.eq(r.H_SCORE),"fresh_validation_scenarios_expected"].iloc[0],1)
            checks=pd.read_parquet(ex.out/"metadata/reproduction_checks.parquet");self.assertNotIn("H",set(checks.method))


if __name__=="__main__":unittest.main()
