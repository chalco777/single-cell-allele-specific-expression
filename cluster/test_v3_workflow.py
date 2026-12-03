import json,tempfile,unittest
from pathlib import Path
from v3_pipeline import retry,protected_frontier

class WorkflowTests(unittest.TestCase):
    def test_two_retries_and_resume(self):
        with tempfile.TemporaryDirectory() as td:
            state=Path(td)/"attempt.json";done=Path(td)/"done";calls=[]
            def work():
                calls.append(1)
                if len(calls)<3:raise OSError("transient fixture")
                done.write_text("ok")
            self.assertTrue(retry(state,work,done.exists));self.assertEqual(len(calls),3)
            self.assertTrue(retry(state,work,done.exists));self.assertEqual(len(calls),3)
    def test_never_fourth_attempt(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/"attempt.json";calls=[]
            def fail():calls.append(1);raise OSError("persistent fixture")
            self.assertFalse(retry(path,fail,lambda:False));self.assertFalse(retry(path,fail,lambda:False));self.assertEqual(len(calls),3)
    def test_failed_ancestor_does_not_deadlock_report(self):
        snap={"1":dict(queue=[],failed=True,dependencies=[]),
              "2":dict(queue=[dict(reason="DependencyNeverSatisfied")],failed=False,dependencies=["1"]),
              "3":dict(queue=[dict(reason="Dependency")],failed=False,dependencies=["2"])}
        frontier,blocked=protected_frontier(snap);self.assertEqual(frontier,[]);self.assertEqual(set(blocked),{"2","3"})
    def test_running_frontier_waited(self):
        snap={"1":dict(queue=[dict(reason="node")],failed=False,dependencies=[]),
              "2":dict(queue=[dict(reason="Dependency")],failed=False,dependencies=["1"])}
        frontier,blocked=protected_frontier(snap);self.assertEqual(frontier,["1"]);self.assertEqual(blocked,[])
if __name__=="__main__":unittest.main()
