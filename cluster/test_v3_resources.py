import unittest
from v3_resources import envelope,spare_cap

def arr(job,n,cpu=4,mem=16384,running=None,total=100):
 return dict(job=job,array=True,running=n if running is None else running,pending=total-(n if running is None else running),throttle=n,cpus=cpu,memory_mb=mem)
class ResourcesTests(unittest.TestCase):
 def test_preserves_calibration_slots_and_reserves_controllers(self):
  g=[arr('cal',10),arr('fastcal',12),arr('real',3,total=3),arr('fastreal',2,total=2),arr('fastsens',2),arr('sens',5)]
  self.assertEqual(spare_cap(g,g[-1]),5);self.assertEqual(envelope(g)['cpus'],140)
  self.assertEqual(envelope(g)['memory_gb'],560)
 def test_running_above_reduced_throttle_still_counts(self):
  g=[arr('cal',10),arr('fastcal',4,running=12),arr('real',3,total=3),arr('fastreal',2,total=2),arr('fastsens',2),arr('sens',5)]
  self.assertEqual(spare_cap(g,g[-1]),5)
 def test_finished_stage_frees_capacity(self):
  g=[arr('cal',10),arr('real',3,total=3),arr('fastreal',2,total=2),arr('fastsens',2),arr('sens',5)]
  self.assertEqual(spare_cap(g,g[-1]),17);self.assertEqual(envelope(g,{'sens':17})['cpus'],140)
 def test_memory_budget_can_bind(self):
  g=[arr('large',4,cpu=4,mem=140*1024,total=4),arr('sens',1,mem=32*1024)]
  self.assertEqual(spare_cap(g,g[-1]),3)
if __name__=='__main__':unittest.main()
