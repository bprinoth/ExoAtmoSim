import unittest
from exoatmosim.telluric_correction.adaptive import consensus

def candidate(segment, column, error=.06, bound=False, support=20):
    return dict(segment=segment,column=column,conditional_error=error,
                at_bound=bound,support_pixels=support,local_robust_rms=1.)

class AdaptiveTests(unittest.TestCase):
    def test_consensus(self):
        value, names, status=consensus([
            candidate('a',1.),candidate('b',1.04),candidate('c',1.02),
            candidate('outlier',2.4),candidate('bound',3.,bound=True),
            candidate('weak',.8,support=2)],1.)
        self.assertEqual(names,['a','b','c'])
        self.assertEqual(status,'consensus')
        self.assertAlmostEqual(value,1.02)

    def test_no_constraint(self):
        self.assertEqual(consensus([candidate('a',1.,error=.8)],1.2),
                         (1.2,[],'unconstrained'))

    def test_single_segment_is_labelled(self):
        self.assertEqual(consensus([candidate('a',1.1)],1.),
                         (1.1,['a'],'single_segment'))
