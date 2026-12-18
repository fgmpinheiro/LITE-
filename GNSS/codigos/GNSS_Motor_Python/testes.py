import unittest
import numpy as np
from motor import lagrange, estimate, NORM, frame, geographic
from posicao import REF, AXES

class Testes(unittest.TestCase):
    def test_interpolacao(self):
        np.testing.assert_allclose(lagrange(np.arange(11.)),np.eye(11))
        u=np.array([.1,4.7,5.2,9.95])
        np.testing.assert_allclose(lagrange(u)@(np.arange(11.)**7),u**7,atol=1e-7)

    def test_referencia(self):
        p,l,h=geographic(REF)
        np.testing.assert_allclose([np.degrees(p[0]),np.degrees(l[0]),h[0]],
                                   [-3.87754880,-38.42554058,21.75],atol=.0003)
        np.testing.assert_allclose(AXES@AXES.T,np.eye(3),atol=1e-12)

    def test_sintetico(self):
        # Receptor artificial deslocado da CEEU com relógio adiantado em 1234 m.
        truth=REF[0]+np.array([15000,-7000,5000])
        az=np.radians(np.arange(0,360,45))
        el=np.radians([30,50,20,76,28,65,23,44])
        enu=np.stack([np.cos(el)*np.sin(az),np.cos(el)*np.cos(az),np.sin(el)],axis=1)
        sats=truth+2.2e7*enu@AXES
        ranges=NORM(sats-truth)+1234
        obs=np.tile(ranges,(2,1))
        obs[1,3:]=np.nan
        state,dop,ok,res=estimate(np.tile(sats,(2,1,1)),obs,10,{'sagnac','troposfera'})
        self.assertEqual(ok.tolist(),[True,False])
        np.testing.assert_allclose(state[0],np.r_[truth,1234],atol=1e-5,rtol=0)
        self.assertLess(NORM(res[0]),1e-5)
        self.assertAlmostEqual(dop[0,4]**2,dop[0,0]**2+dop[0,1]**2+dop[0,3]**2)

if __name__=='__main__':
    unittest.main()
