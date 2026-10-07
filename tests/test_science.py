"""Independent identities and numerical checks, rather than copied outputs alone."""
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.integrate import quad
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from bvp4.green_function import green, phi_kernel, W, A_G, Gamma_G, green_dz, green_dz2, green_dz3, first_eigenvalue
from bvp4.solver import solve_nystrom, solve_collocation, psi, trapezoid_weights

class KernelTests(unittest.TestCase):
    def test_symmetry_positivity_maximum(self):
        x = np.linspace(0, 1, 101)
        G = green(x[:, None], x[None, :], 1., 2.)
        np.testing.assert_allclose(G, G.T, atol=1e-15)
        self.assertGreater(G[1:, 1:].min(), 0.)
        self.assertAlmostEqual(G.max(), Gamma_G(1., 2.), places=14)

    def test_factorization_by_independent_quadrature(self):
        for z, s in [(0.2, 0.7), (0.8, 0.3), (1., 1.)]:
            value = quad(lambda t: phi_kernel(1., z, t)*phi_kernel(2., t, s),
                         0, 1, points=sorted(set([z, s])), epsabs=1e-12)[0]
            self.assertAlmostEqual(value, green(z, s, 1., 2.), places=11)

    def test_integral_and_eigenfunction(self):
        for z in [0.17, 0.53, 1.]:
            integral = quad(lambda s: green(z,s,1.,2.),0,1,points=[z],epsabs=1e-12)[0]
            self.assertAlmostEqual(integral, W(z,1.,2.),places=11)
            response = quad(lambda s: green(z,s,1.,2.)*np.sin(np.pi*s/2),0,1,points=[z],epsabs=1e-12)[0]
            self.assertAlmostEqual(response, np.sin(np.pi*z/2)/first_eigenvalue(1.,2.),places=11)
        self.assertAlmostEqual(W(1.,1.,2.),A_G(1.,2.),places=14)

    def test_derivative_jump_and_boundaries(self):
        s=0.37
        self.assertAlmostEqual(green_dz3(s+1e-9,s,1.,2.)-green_dz3(s-1e-9,s,1.,2.),1.,places=7)
        self.assertEqual(green(0,s,1.,2.),0.)
        self.assertEqual(green_dz2(0,s,1.,2.),0.)
        self.assertEqual(green_dz(1,s,1.,2.),0.)
        self.assertEqual(green_dz3(1,s,1.,2.),0.)
        self.assertAlmostEqual(green_dz3(1,1,1.,2.),-1.)

class SolverTests(unittest.TestCase):
    def test_projection_and_weights(self):
        np.testing.assert_array_equal(psi([-2,0,.3,1,3]),[0,0,.3,1,1])
        self.assertAlmostEqual(trapezoid_weights(73).sum(),1.)

    def test_endpoint_defect(self):
        solution=solve_nystrom(1.,2.,10.,N=100)
        for x,k in [(0,0),(0,2),(1,1)]:
            self.assertAlmostEqual(solution.derivative_k(x,k)[0],0.,places=14)
        self.assertAlmostEqual(solution.derivative_k(1,3)[0],-10.*solution.F[-1]/200,places=13)

    def test_collocation_and_mesh_order(self):
        col,_=solve_collocation(1.,2.,10.,tol=1e-10)
        x=np.linspace(0,1,801)
        errors=[]
        for N in [50,100,200]:
            solution=solve_nystrom(1.,2.,10.,N=N,tol=1e-14)
            errors.append(np.max(np.abs(solution(x)-col.sol(x)[0])))
        orders=np.log2(np.array(errors[:-1])/errors[1:])
        self.assertTrue(np.all((orders>1.9)&(orders<2.1)),orders)
        self.assertLess(errors[-1],1.2e-6)
        self.assertLess(np.max(np.abs([col.sol(0)[0],col.sol(0)[2],col.sol(1)[1],col.sol(1)[3]])),1e-12)

    def test_manufactured_solution(self):
        # u=sin(pi*z/2) solves L u=mu1*sin(pi*z/2), with all four BCs.
        mu=first_eigenvalue(1.,2.)
        solution=solve_nystrom(1.,2.,1.,f=lambda z,u,v: mu*np.sin(np.pi*z/2),N=300)
        self.assertLess(np.max(np.abs(solution.u-np.sin(np.pi*solution.z/2))),1e-9)

    def test_invalid_inputs_and_failed_iterations(self):
        for N in [0,-1,2.5]:
            with self.assertRaises(ValueError): trapezoid_weights(N)
        with self.assertRaises(ValueError): solve_nystrom(2.,1.,10.)
        with self.assertRaises(ValueError): solve_nystrom(1.,2.,10.,u0=[0])
        with self.assertRaises(RuntimeError): solve_nystrom(1.,2.,10.,maxit=1)
        with self.assertRaises(RuntimeError): solve_collocation(1.,2.,10.,max_outer=1)

if __name__ == "__main__":
    unittest.main()
