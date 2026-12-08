import unittest
import numpy as np
from src.adsorption import langmuir, freundlich, sips, lj, coulomb, lattice_gcmc, b_temperature, load_data

class TestAdsorption(unittest.TestCase):
    def test_sips_reduces_to_langmuir(self):
        p=np.array([0,.1,1,10]);np.testing.assert_allclose(sips(p,5,2,1),langmuir(p,5,2))
    def test_zero_loading(self):
        self.assertEqual(langmuir(0,5,2),0);self.assertEqual(freundlich(0,2,.5),0)
    def test_lj_min(self):
        self.assertAlmostEqual(lj(2**(1/6)*.35,1.2,.35),-1.2)
    def test_charge_sign(self):
        self.assertLess(coulomb(.4,.5,-.3),0);self.assertGreater(coulomb(.4,.5,.3),0)
    def test_pressure_groups(self):
        raw,data=load_data();self.assertEqual(len(raw),272);self.assertEqual(len(data),253)
        self.assertFalse(data.duplicated(['gas','temperature_K','pressure_bar']).any())
    def test_temperature(self):
        self.assertGreater(b_temperature(293),b_temperature(333))
    def test_mc(self):
        for z in [.2,1.,4.]:
            c,a=lattice_gcmc(z);self.assertLess(abs(c.mean()/128-z/(1+z)),.025)
            self.assertTrue(np.all((c>=0)&(c<=128)));self.assertTrue(0<=a<=1)

if __name__=='__main__':unittest.main()
