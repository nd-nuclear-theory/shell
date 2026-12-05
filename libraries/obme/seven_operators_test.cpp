/****************************************************************
  seven_operators_test.cpp
  
  Tests of the single-particle reduced matrix elements of the
  "seven operators" (obme/seven_operators.h).

  Only the public interface of seven_operators.h is used:
    - shell::SevenOperatorParityChange
    - shell::SevenOperator
  No implementation code is duplicated here.

  Tests:
    1. Analytic HO values of Donnelly & Haxton [1] (y = (qb/2)^2 = 1/4)
    2. Selection rules (parity, triangle) => 0
    3. Identity  Omega'_J = Omega_J + Sigma''_J / 2
    4. Parity change g0 returned by SevenOperatorParityChange
    5. Translationally invariant (CM) factor c = -sqrt((A-1)/A):
       at fixed q, ratio A=6 / A=1 must be
         1    for M_J, Sigma_J, Sigma'_J, Sigma''_J
         c^2  for Delta_J, Delta'_J, Omega_J
       (convention of the Python SevenOperators package)
    6. Reference values from the Python SevenOperators package
       (A = 6, CM correction on, q -> c q)


  Victor Duménil
  University of Notre Dame & LPC Caen



  [1] : Multipole operators in semileptonic weak and electromagnetic interactions 
        with nuclei: Harmonic oscillator single-particle matrix elements, 
        TW Donnelly, WC Haxton - Atomic Data and Nuclear Data Tables, 1979
  [2] : SevenOperators, a Mathematica script for harmonic oscillator nuclear 
        matrix elements arising in semileptonic electroweak interactions
        W Haxton, C Lunardini - Computer Physics Communications, 2008
  [3] : Semileptonic weak and electromagnetic interactions with nuclei: Nuclear 
        current operators through order (v/c) nucleon2
        BD Serot - Nuclear Physics A, 1978


  TO DO : 
    - Add the other 'seven operators' in ref [3]
        
****************************************************************/

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>

#include "obme/seven_operators.h"

using shell::SevenOperatorType;

namespace {

int n_tests = 0;
int n_failures = 0;

void Check(const std::string& label, double value, double expected, double tol = 1e-10)
{
  ++n_tests;
  const bool ok = std::abs(value - expected) <= tol * std::max(1.0, std::abs(expected));
  if (!ok) ++n_failures;
  std::printf("  [%s] %-58s got % .12e  expected % .12e\n",
              ok ? " OK " : "FAIL", label.c_str(), value, expected);
}

// HO length and momentum giving y = (q b / 2)^2 = 1/4
constexpr double kB = 1.0;
constexpr double kY = 0.25;
const double kQ = 2.0 * std::sqrt(kY) / kB;

// Common DH prefactor  y^{(J-K)/2} e^{-y} / sqrt(4 pi)
double DHPrefactor(int J, int K)
{
  return std::pow(kY, (J - K) / 2.0) * std::exp(-kY) / std::sqrt(4.0 * M_PI);
}

// Shorthand for the matrix element <nf lf jf || O_J || ni li ji>
double ME(SevenOperatorType op,
          int ni, int li, double ji,
          int nf, int lf, double jf,
          int J, double q = kQ, int A = 1)
{
  return shell::SevenOperator(op, ni, li, ji, kB, nf, lf, jf, kB, J, q, A);
}

////////////////////////////////////////////////////////////////
// 1. Donnelly & Haxton analytic values  (A = 1: no CM correction)
////////////////////////////////////////////////////////////////
void TestDonnellyHaxton()
{
  std::printf("\n1. Donnelly & Haxton analytic HO values (y = 1/4, A = 1)\n");
  const double y = kY;

  // p. 111 example: 0d5/2 -> 0d5/2, J = 1
  Check("Delta_1   0d5/2 -> 0d5/2",
        ME(SevenOperatorType::kDeltaJ, 0, 2, 2.5, 0, 2, 2.5, 1),
        DHPrefactor(1, 1) * 2.0 / 5.0 * std::sqrt(35.0) * (-1.0 + 2.0 / 5.0 * y));
  Check("Sigma'_1  0d5/2 -> 0d5/2",
        ME(SevenOperatorType::kSigmaJP, 0, 2, 2.5, 0, 2, 2.5, 1),
        DHPrefactor(1, 1) * 2.0 / 5.0 * std::sqrt(35.0) * (1.0 - 8.0 / 5.0 * y + 12.0 / 35.0 * y * y));

  // Table III: 0s1/2 -> 0p1/2, J = 1
  Check("M_1       0s1/2 -> 0p1/2",
        ME(SevenOperatorType::kMJ, 0, 0, 0.5, 0, 1, 0.5, 1),
        DHPrefactor(1, 2) * std::sqrt(3.0) * 2.0 / 3.0 * (0.0 - 1.0 * y));
  Check("Delta'_1  0s1/2 -> 0p1/2",
        ME(SevenOperatorType::kDeltaJP, 0, 0, 0.5, 0, 1, 0.5, 1),
        DHPrefactor(1, 2) * 1.0 / 6.0 * std::sqrt(6.0) * 1.0);
  Check("Sigma_1   0s1/2 -> 0p1/2",
        ME(SevenOperatorType::kSigmaJ, 0, 0, 0.5, 0, 1, 0.5, 1),
        DHPrefactor(1, 2) * 2.0 / 3.0 * std::sqrt(6.0) * (0.0 + 1.0 * y));

  // Table VI: 0p1/2 -> 0p3/2, J = 1
  Check("Delta_1   0p1/2 -> 0p3/2",
        ME(SevenOperatorType::kDeltaJ, 0, 1, 0.5, 0, 1, 1.5, 1),
        DHPrefactor(1, 1) * 1.0 / 3.0 * std::sqrt(2.0) * (-1.0));
  Check("Sigma'_1  0p1/2 -> 0p3/2",
        ME(SevenOperatorType::kSigmaJP, 0, 1, 0.5, 0, 1, 1.5, 1),
        DHPrefactor(1, 1) * 4.0 / 3.0 * std::sqrt(2.0) * (-1.0 + 0.5 * y));
  Check("Sigma''_1 0p1/2 -> 0p3/2",
        ME(SevenOperatorType::kSigmaJPP, 0, 1, 0.5, 0, 1, 1.5, 1),
        DHPrefactor(1, 1) * 4.0 / 3.0 * (-1.0 + 1.0 * y));
  Check("Omega'_1  0p1/2 -> 0p3/2",
        ME(SevenOperatorType::kOmegaJP, 0, 1, 0.5, 0, 1, 1.5, 1),
        DHPrefactor(1, 1) * (-1.0));

  // Table IX: 0p1/2 -> 0d5/2, J = 3
  Check("M_3       0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kMJ, 0, 1, 0.5, 0, 2, 2.5, 3),
        DHPrefactor(3, 2) * std::sqrt(15.0) * 4.0 / 15.0 * (0.0 - 1.0 * y));
  Check("Delta'_3  0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kDeltaJP, 0, 1, 0.5, 0, 2, 2.5, 3),
        DHPrefactor(3, 2) * 2.0 / 15.0 * std::sqrt(5.0) * 1.0);
  Check("Sigma_3   0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kSigmaJ, 0, 1, 0.5, 0, 2, 2.5, 3),
        DHPrefactor(3, 2) * 8.0 / 15.0 * std::sqrt(5.0) * (0.0 - 1.0 * y));

  // Table X: 0p1/2 -> 0d5/2, J = 2
  Check("Delta_2   0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kDeltaJ, 0, 1, 0.5, 0, 2, 2.5, 2),
        DHPrefactor(2, 1) * 2.0 / 15.0 * std::sqrt(10.0) * (-1.0));
  Check("Sigma'_2  0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kSigmaJP, 0, 1, 0.5, 0, 2, 2.5, 2),
        DHPrefactor(2, 1) * 4.0 / 5.0 * std::sqrt(10.0) * (-1.0 + 1.0 / 3.0 * y));
  Check("Sigma''_2 0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kSigmaJPP, 0, 1, 0.5, 0, 2, 2.5, 2),
        DHPrefactor(2, 1) * 8.0 / 15.0 * std::sqrt(15.0) * (-1.0 + 0.5 * y));
  Check("Omega'_2  0p1/2 -> 0d5/2",
        ME(SevenOperatorType::kOmegaJP, 0, 1, 0.5, 0, 2, 2.5, 2),
        DHPrefactor(2, 1) * 1.0 / 5.0 * std::sqrt(15.0) * (-1.0));
}

////////////////////////////////////////////////////////////////
// 2. Selection rules
////////////////////////////////////////////////////////////////
void TestSelectionRules()
{
  std::printf("\n2. Selection rules\n");
  // parity: 0s1/2 -> 0p1/2 with J = 1 is normal parity => abnormal ops vanish
  Check("Delta_1   0s1/2 -> 0p1/2 (wrong parity)",
        ME(SevenOperatorType::kDeltaJ, 0, 0, 0.5, 0, 1, 0.5, 1), 0.0);
  Check("Sigma'_1  0s1/2 -> 0p1/2 (wrong parity)",
        ME(SevenOperatorType::kSigmaJP, 0, 0, 0.5, 0, 1, 0.5, 1), 0.0);
  // parity: 0p1/2 -> 0p3/2 with J = 1 is abnormal => normal ops vanish
  Check("M_1       0p1/2 -> 0p3/2 (wrong parity)",
        ME(SevenOperatorType::kMJ, 0, 1, 0.5, 0, 1, 1.5, 1), 0.0);
  Check("Sigma_1   0p1/2 -> 0p3/2 (wrong parity)",
        ME(SevenOperatorType::kSigmaJ, 0, 1, 0.5, 0, 1, 1.5, 1), 0.0);
  // triangle: 1/2, 1/2, J = 2 impossible
  Check("M_2       0s1/2 -> 0s1/2 (triangle)",
        ME(SevenOperatorType::kMJ, 0, 0, 0.5, 0, 0, 0.5, 2), 0.0);
  Check("Omega_3   0p1/2 -> 0p3/2 (triangle)",
        ME(SevenOperatorType::kOmegaJ, 0, 1, 0.5, 0, 1, 1.5, 3), 0.0);
}

////////////////////////////////////////////////////////////////
// 3. Omega' = Omega + Sigma''/2
////////////////////////////////////////////////////////////////
void TestOmegaPrimeIdentity()
{
  std::printf("\n3. Omega'_J = Omega_J + Sigma''_J / 2\n");
  struct Case { int ni, li; double ji; int nf, lf; double jf; int J; int A; };
  const Case cases[] = {
    {0, 1, 0.5, 0, 1, 1.5, 1, 1}, {1, 0, 0.5, 0, 1, 0.5, 0, 1},
    {0, 2, 1.5, 1, 1, 0.5, 2, 6}, {0, 3, 3.5, 0, 2, 2.5, 2, 6},
  };
  for (const auto& c : cases) {
    const double om  = ME(SevenOperatorType::kOmegaJ,   c.ni, c.li, c.ji, c.nf, c.lf, c.jf, c.J, kQ, c.A);
    const double spp = ME(SevenOperatorType::kSigmaJPP, c.ni, c.li, c.ji, c.nf, c.lf, c.jf, c.J, kQ, c.A);
    const double omp = ME(SevenOperatorType::kOmegaJP,  c.ni, c.li, c.ji, c.nf, c.lf, c.jf, c.J, kQ, c.A);
    char label[96];
    std::snprintf(label, sizeof(label), "(n%d l%d j%.1f) -> (n%d l%d j%.1f) J=%d A=%d",
                  c.ni, c.li, c.ji, c.nf, c.lf, c.jf, c.J, c.A);
    Check(label, omp, om + 0.5 * spp);
  }
}

////////////////////////////////////////////////////////////////
// 4. Parity change
////////////////////////////////////////////////////////////////
void TestParityChange()
{
  std::printf("\n4. SevenOperatorParityChange\n");
  for (int J = 0; J <= 3; ++J) {
    Check("g0(M_J)      J=" + std::to_string(J),
          shell::SevenOperatorParityChange(SevenOperatorType::kMJ, J), J % 2);
    Check("g0(Sigma'_J) J=" + std::to_string(J),
          shell::SevenOperatorParityChange(SevenOperatorType::kSigmaJP, J), (J + 1) % 2);
  }
}

////////////////////////////////////////////////////////////////
// 5. CM factor scaling at fixed q
////////////////////////////////////////////////////////////////
void TestCMScaling()
{
  std::printf("\n5. Translationally invariant factor (fixed q, A=6 vs A=1)\n");
  const int A = 6;
  const double c = -std::sqrt((A - 1.0) / A);
  struct Case { SevenOperatorType op; const char* name; double power;
                int ni, li; double ji; int nf, lf; double jf; int J; };
  const Case cases[] = {
    {SevenOperatorType::kMJ,       "M_1      ", 0, 0, 0, 0.5, 0, 1, 0.5, 1},
    {SevenOperatorType::kSigmaJ,   "Sigma_1  ", 0, 0, 0, 0.5, 0, 1, 0.5, 1},
    {SevenOperatorType::kSigmaJP,  "Sigma'_1 ", 0, 0, 1, 0.5, 0, 1, 1.5, 1},
    {SevenOperatorType::kSigmaJPP, "Sigma''_1", 0, 0, 1, 0.5, 0, 1, 1.5, 1},
    {SevenOperatorType::kDeltaJ,   "Delta_1  ", 2, 0, 1, 0.5, 0, 1, 1.5, 1},
    {SevenOperatorType::kDeltaJP,  "Delta'_1 ", 2, 0, 0, 0.5, 0, 1, 0.5, 1},
    {SevenOperatorType::kOmegaJ,   "Omega_1  ", 2, 0, 1, 0.5, 0, 1, 1.5, 1},
  };
  for (const auto& k : cases) {
    const double v1 = ME(k.op, k.ni, k.li, k.ji, k.nf, k.lf, k.jf, k.J, kQ, 1);
    const double vA = ME(k.op, k.ni, k.li, k.ji, k.nf, k.lf, k.jf, k.J, kQ, A);
    Check(std::string(k.name) + " ratio A=6/A=1 (c^" + std::to_string(int(k.power)) + ")",
          vA / v1, std::pow(c, k.power));
  }
}

////////////////////////////////////////////////////////////////
// 6. Reference values from the Python package
//    (CM_CORRECTION = True, A = 6, q0 = 1 fm^-1, b = 1 fm,
//     q passed to SevenOperator = c q0, as in SevenOperatorsOneBodyOperator)
////////////////////////////////////////////////////////////////
void TestPythonReference()
{
  std::printf("\n6. Python SevenOperators reference (A = 6, CM on, q0 = 1)\n");
  const int A = 6;
  const double q = -std::sqrt((A - 1.0) / A) * 1.0;
  struct Case { SevenOperatorType op; const char* name;
                int ni, li; double ji; int nf, lf; double jf; int J; double ref; };
  const Case cases[] = {
    {SevenOperatorType::kMJ, "M_2       (1,0,0.5) -> (0,2,1.5)", 1, 0, 0.5, 0, 2, 1.5, 2, 7.209443783076086e-02},
    {SevenOperatorType::kDeltaJ, "Delta_1   (0,1,1.5) -> (1,1,0.5)", 0, 1, 1.5, 1, 1, 0.5, 1, 1.185545718045653e-02},
    {SevenOperatorType::kDeltaJP, "Delta'_1  (1,0,0.5) -> (0,1,1.5)", 1, 0, 0.5, 0, 1, 1.5, 1, -2.381973485286923e-01},
    {SevenOperatorType::kSigmaJ, "Sigma_2   (0,1,1.5) -> (1,1,0.5)", 0, 1, 1.5, 1, 1, 0.5, 2, 3.901508294866502e-02},
    {SevenOperatorType::kSigmaJP, "Sigma'_2  (0,2,2.5) -> (1,1,1.5)", 0, 2, 2.5, 1, 1, 1.5, 2, 9.605801505796874e-02},
    {SevenOperatorType::kSigmaJPP, "Sigma''_2 (0,2,2.5) -> (1,1,1.5)", 0, 2, 2.5, 1, 1, 1.5, 2, 8.751408626606885e-02},
    {SevenOperatorType::kOmegaJ, "Omega_0   (1,0,0.5) -> (0,1,0.5)", 1, 0, 0.5, 0, 1, 0.5, 0, 3.487400835499101e-01},
    {SevenOperatorType::kOmegaJ, "Omega_2   (0,3,2.5) -> (1,2,2.5)", 0, 3, 2.5, 1, 2, 2.5, 2, 5.532497538642952e-02},
    {SevenOperatorType::kOmegaJP, "Omega'_1  (1,1,1.5) -> (0,1,0.5)", 1, 1, 1.5, 0, 1, 0.5, 1, -2.035689843399586e-01},
  };
  for (const auto& k : cases)
    Check(k.name, ME(k.op, k.ni, k.li, k.ji, k.nf, k.lf, k.jf, k.J, q, A), k.ref, 1e-9);
}

}  // namespace

////////////////////////////////////////////////////////////////
// main
////////////////////////////////////////////////////////////////
int main()
{
  TestDonnellyHaxton();
  TestSelectionRules();
  TestOmegaPrimeIdentity();
  TestParityChange();
  TestCMScaling();
  TestPythonReference();

  std::printf("\n%d / %d tests passed\n", n_tests - n_failures, n_tests);
  return n_failures == 0 ? 0 : 1;
}
