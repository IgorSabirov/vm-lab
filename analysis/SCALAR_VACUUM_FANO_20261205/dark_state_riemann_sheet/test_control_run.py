import unittest
import mpmath as mp
import control_run as cr

class DarkStateControlRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mp.mp.dps=50
        cr.setup()

    def test_exact_dark_eigenpair(self):
        self.assertLess(mp.norm(cr.M0*cr.D0-cr.ED*cr.D0),mp.mpf("1e-45"))
        self.assertLess(mp.norm(cr.W0.T*cr.D0),mp.mpf("1e-45"))

    def test_basis_orthonormal_and_complete(self):
        self.assertLess(mp.norm(cr.U.T*cr.U-mp.eye(2)),mp.mpf("1e-45"))
        self.assertLess(mp.norm(cr.D0*cr.D0.T+cr.U*cr.U.T-mp.eye(3)),mp.mpf("1e-45"))

    def test_exact_energy_differs_from_legacy(self):
        self.assertLess(abs(cr.ED-(mp.mpf("1.2")-mp.sqrt(2)/10)),mp.mpf("1e-48"))
        self.assertGreater(abs(cr.ED-mp.mpf("1.058578641840683")),mp.mpf("1e-10"))

    def test_selected_sheet_has_two_open_two_closed_channels(self):
        self.assertEqual(cr.SHEET,(-1,-1,1,1))
        self.assertEqual([cr.ED>a+b for _,a,b in cr.CHANNELS],[True,True,False,False])

    def test_schur_and_determinant_roots_agree(self):
        e=mp.mpf("1e-4"); W=cr.coupling(e); zs=cr.solve_schur(e)
        zd=mp.findroot(lambda z:cr.determinant(z,W),zs,solver="newton",
                       tol=mp.mpf("1e-45"),maxsteps=100,verify=False)
        self.assertLess(abs(zs-zd),mp.mpf("1e-40"))
        self.assertLess(abs(cr.schur(zs,W)),mp.mpf("1e-40"))

    def test_quadratic_width_is_positive(self):
        e=mp.mpf("1e-4"); z=cr.solve_schur(e); gamma=-2*mp.im(z)
        self.assertGreater(gamma,0)
        self.assertLess(abs(gamma/e**2-mp.mpf("0.06762")),mp.mpf("1e-4"))

    def test_self_energy_factorization(self):
        r=cr.run()["certificates"]["self_energy_factorization_residual_at_1_3_minus_0_1i"]
        self.assertLess(mp.mpf(r),mp.mpf("1e-40"))

if __name__=="__main__":
    unittest.main()
