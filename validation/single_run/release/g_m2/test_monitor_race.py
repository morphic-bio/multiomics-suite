import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch
p=Path(__file__).with_name('run_timed.py')
spec=importlib.util.spec_from_file_location('gate_monitor',p)
monitor=importlib.util.module_from_spec(spec);spec.loader.exec_module(monitor)
class MonitorRace(unittest.TestCase):
    def test_new_child_is_owned_when_membership_is_refreshed(self):
        events=[]
        def observed():events.append('query');return {101}
        def current_tree(root):
            self.assertEqual(root,100);self.assertEqual(events,['query'])
            events.append('tree');return {100,101}
        with patch.object(monitor,'star_pids',observed),patch.object(monitor,'descendants',current_tree):
            self.assertEqual(monitor.outside_star_pids(100,set()),set())
    def test_real_external_aligner_is_retained(self):
        with patch.object(monitor,'star_pids',return_value={101,202}),patch.object(monitor,'descendants',return_value={100,101}):
            self.assertEqual(monitor.outside_star_pids(100,set()),{202})
    def test_preexisting_aligner_is_never_waived(self):
        with patch.object(monitor,'star_pids',return_value={101}),patch.object(monitor,'descendants',return_value={100,101}):
            self.assertEqual(monitor.outside_star_pids(100,{101}),{101})
if __name__=='__main__':unittest.main()
