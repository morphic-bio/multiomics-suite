"""Direction summaries retain true results beside missing exported evidence."""
import unittest

import numpy as np
import pandas as pd

from aggregate_findings import summarize_directions, yes


class DirectionSummary(unittest.TestCase):
    def test_boolean_export_encodings(self):
        for value in [True, np.bool_(True), 1, 1.0, 'True', 'true']:
            self.assertTrue(yes(value))
        for value in [False, np.bool_(False), 0, 0.0, None, np.nan, 'False', '']:
            self.assertFalse(yes(value))

    def test_missing_seed_evidence_does_not_erase_other_directions(self):
        frame=pd.DataFrame(dict(
            sample=['hiv']*3, definition=['stage']*3, modality=['program']*3,
            finding=['score']*3, mode=['native']*3, seed=[1,2,4],
            shared_current_value=[2,-1,np.nan],
            shared_published_chain_value=[-3,-2,2],
            shared_direction_agrees=[0.,1.,np.nan],
            historical_published_value=[1]*3, historical_suite_value=[1]*3,
            mean_difference=[1,-1,np.nan], same_direction_as_historical=[1.,0.,np.nan]))
        result=summarize_directions(frame).iloc[0]
        self.assertEqual(result.seeds_missing,2)
        self.assertEqual(result.shared_evaluable,2)
        self.assertEqual(result.shared_direction_holds,1)
        self.assertEqual(result.fixed_historical_shared_direction_holds,1)
        self.assertEqual(result.whole_cohort_direction_holds,1)
        self.assertIn('s4:NA',result.shared_values)


if __name__=='__main__':
    unittest.main()
