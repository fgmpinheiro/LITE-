"""Verificações de independência do relógio, ambiguidades, suavização e relatório."""
import unittest
import numpy as np
import fase, comparar, iwv
from datetime import datetime

class Teste(unittest.TestCase):
    def test_sintetico(self):
        f=fase.Kalman()
        hist=[]
        j=np.arange(9)
        for i in range(240):
            el=np.radians(42+28*np.sin(.013*i+j))
            s=np.sin(el)
            md,mw=fase.mapping(s)
            # ZTD de 2,62 m, relógio comum com saltos, ambiguidades em m.
            code=2.62*mw+100000*(i%4)
            phase=code+10*j+((j==3)&(i>=120))*3.2
            slip=(j==3)&(i==120)
            r=np.column_stack([j,s,mw,code,phase,np.zeros(9),slip,np.zeros(9)])
            row=f.step(i*30,r)
            if i==120: self.assertEqual(row[-1],1)
            hist.append((row,f.x.copy(),f.P.copy(),f.pred,f.reset))
        self.assertAlmostEqual(row[1],2.62,delta=.001)
        sm=fase.smooth(hist)
        self.assertAlmostEqual(sm[-1][1],row[1],places=9)
        self.assertLess(sm[0][2],hist[0][0][2])
        self.assertAlmostEqual(sm[0][1],2.62,delta=.001)
        self.assertEqual(f.step(20000,r)[-1],9)

    def test_calibracao(self):
        cal=fase.antex(datetime(2011,4,3).date())
        self.assertIn(-1,cal)
        self.assertIn(2,cal)
        np.testing.assert_allclose(fase.mapping(np.ones(2)),1,atol=1e-12)
        self.assertAlmostEqual(fase.A+fase.B,1.)

    def test_series(self):
        r=comparar.compute(comparar.ROOT/'era5.json')
        self.assertEqual(len({x['GPST'][:10] for x in r}),25)
        self.assertEqual(len(r),len({x['GPST'] for x in r}))
        for x in r:
            if not x['comum']: continue
            for key in comparar.METHODS:
                z=x['ZTD_'+key+'_m']
                self.assertTrue(np.isfinite(z))
                self.assertAlmostEqual((z-x['ZHD_m'])*iwv.factor(x['Tm_K']),x['IWV_'+key+'_kg_m2'])
            self.assertLessEqual(x['sigma_ZTD_LITE_RTS_m'],x['sigma_ZTD_LITE_m']+1e-8)
        metrics=comparar.statistics(r)
        for m in metrics:
            self.assertGreaterEqual(m['RMSE']+1e-10,m['MAE'])
            self.assertAlmostEqual(m['media_A']-m['media_B'],m['vies_A_menos_B'])
if __name__=='__main__': unittest.main()
