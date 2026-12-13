from pathlib import Path
import csv,json,re,sys,unittest
import openpyxl
import pandas as pd
from scipy.stats import fisher_exact
r=Path(sys.argv[1]);sys.argv=sys.argv[:1]
class RevisionChecks(unittest.TestCase):
 def test_singletons_and_shared_families(self):
  t=pd.read_csv(r/'reproduction/E_bgc/results/gcf_table.tsv',sep='\t');m=t[t.regions>1]
  self.assertEqual(len(m),249);self.assertEqual(sum(m.sites.str.contains(',')),60);self.assertEqual(sum(~m.sites.str.contains(',')),189)
 def test_sox_test_from_workbook(self):
  s=pd.read_excel(r/'Supplementary_Tables_S1_to_S15.xlsx',sheet_name='Table S10',header=2)
  n=[int((s[s.site_norm==site]['Sox thiosulfate oxidation system']>0).sum()) for site in ['Site59','Site60']]
  self.assertEqual(n,[0,16]);self.assertAlmostEqual(fisher_exact([[16,64],[0,131]]).pvalue,6.547324033524179e-8,places=15)
 def test_outlier_has_deep_amplicon_coverage(self):
  t=pd.read_csv(r/'reproduction/D_profiles/results/es_summary.tsv',sep='\t');a=t[t['sample']=='59-MD1'].iloc[0]
  self.assertEqual(a.genera,23);self.assertEqual(a.reads,500731)
  m=pd.read_csv(r/'reproduction/D_profiles/results/per_sample_metrics.tsv',sep='\t');a=m[(m['sample']=='59-MD1')&(m.method=='EC')].iloc[0]
  self.assertEqual(a.genera,924);self.assertAlmostEqual(a.enriched_ratio,912/23,places=4)
 def test_sample_labels_and_temperature(self):
  w=openpyxl.load_workbook(r/'Supplementary_Tables_S1_to_S15.xlsx',data_only=True)
  for name in ['Table S1','Table S3','Table S5']:
   values=[str(c.value) for row in w[name] for c in row];self.assertFalse(any('60-MR-MD2' in x for x in values));self.assertTrue(any('60-MR-MD1' in x for x in values))
  rows=[list(row) for row in w['Table S2'].values];self.assertTrue(any(a[:5]==['Water temperature','°C',31.5,31.5,52] for a in rows))
 def test_all_21_region_orfs_labelled(self):
  # Unique offsets in the plotting map must cover the 21 archived ORFs in 97,960..118,154.
  s=(r/'scripts/generate_clean_figures.py').read_text();block=s.split('offset_labels = {',1)[1].split('\n    }',1)[0]
  offsets={int(k) for k in re.findall(r'^\s*(-?\d+):',block,re.M)}
  genes=pd.read_csv(r/'analyses-ibex/figures/data/MR60-2_contig_3.tsv',sep='\t')
  reg=genes[(genes.start>=97960)&(genes.end<=118154)]
  self.assertEqual(len(reg),21);self.assertTrue(set(reg.start-95351)<=offsets)
 def test_circular_coordinates_keep_full_contigs(self):
  lengths=json.loads((r/'reproduction/B_comparative/results/replicon/replicon_summary.json').read_text())['contigs']
  for name,f in [('MR60-2','MR60-2_contig_3.tsv'),('MR60-28','MR60-28_contig_1.tsv'),('EQ60_MAG03','MAG03_ctg1401.tsv')]:
   t=pd.read_csv(r/'analyses-ibex/figures/data'/f,sep='\t');rb=t[t.annotation_accessions.fillna('').str.contains('K08965')].iloc[0].start;L=lengths[name]['length_bp']
   rel=(t.start-rb+95351)%L-95351;self.assertTrue((rel>=-95351).all());self.assertTrue((rel<L-95351).all());self.assertEqual(L,lengths[name]['length_bp'])
 def test_claims_and_protocol(self):
  text='\n'.join(p.read_text() for p in (r/'sections').glob('*.tex'))
  self.assertNotIn('sulfide/thiosulfate only in',text);self.assertNotIn('additionally amended with',text);self.assertIn('five days',text);self.assertIn('100\\,rpm',text)
  self.assertNotIn('60-MR-MD2',text);self.assertIn('75.9',text);self.assertIn('divergently',text);self.assertIn('Brownian-threshold',text)
unittest.main(verbosity=2)
