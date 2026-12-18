import unittest
from iwv import *

class Tests(unittest.TestCase):
    def test_fator(self):
        # Constantes em Pa e ZWD em m, cálculo independente em unidades SI.
        self.assertAlmostEqual(factor(285),1e6/(461.522*(.221+3739/285)))
        self.assertAlmostEqual(zhd(1008),2.30109334,places=7)

    def test_direto(self):
        a=calculate(.33,.002,zhd(1008),1008,27)
        self.assertAlmostEqual(a['IWV_direto_kg_m2'],a['IWV_kg_m2'])
        self.assertAlmostEqual(a['Tm_K'],286.308)
        self.assertAlmostEqual(a['sigma_parcial_kg_m2'],.002*factor(286.308))
        with self.assertRaises(ValueError):
            calculate(.33,.002,2.29,100800,27)

    def test_serie(self):
        rec=read_tdp(ROOT/'entrada',None)
        self.assertEqual(len(rec),6681)
        self.assertEqual(rec[0][0]-GPS_UTC,datetime(2011,4,2,23,59,45))
        self.assertTrue(all((b[0]-a[0]).total_seconds()%300==0 for a,b in zip(rec,rec[1:])))
        at=meteo(ROOT/'era5.json')
        with self.assertRaises(ValueError):
            at(datetime(2011,3,1))
        for t,(wet,sigma) in rec:
            temp,p=at(t-GPS_UTC)
            v=calculate(wet,sigma,2.2936092142665965,p,temp)
            self.assertAlmostEqual(v['ZWD_m']+v['ZHD_m'],v['ZTD_m'])
            self.assertGreater(v['IWV_kg_m2'],0)
if __name__=='__main__':
    unittest.main()
