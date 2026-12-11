package ring

import (
	"fmt"
	"math"
	"math/big"
	"testing"

	"github.com/stretchr/testify/require"
	"github.com/tuneinsight/lattigo/v6/utils/sampling"
)

// gaussianTestRandom creates a fresh deterministic stream so repeated test runs and
// integration comparisons use the same random bytes. The fixed key is test-only.
func gaussianTestRandom(t testing.TB) *sampling.KeyedPRNG {
	t.Helper()
	prng, err := sampling.NewKeyedPRNG([]byte("Karney sampler tests"))
	require.NoError(t, err)
	return prng
}

func gaussianKarneyTestSampler(t testing.TB, r *Ring, distribution DiscreteGaussian, montgomery bool) *GaussianSampler {
	t.Helper()
	return NewGaussianSampler(gaussianTestRandom(t), r, distribution, montgomery)
}

// TestGaussianSamplingBoundary verifies routing against an explicitly selected
// path using identical random streams, including after dropping RNS levels.
func TestGaussianSamplingBoundary(t *testing.T) {
	r, err := NewRing(1024, Qi60[:2])
	require.NoError(t, err)
	for _, sigma := range []float64{math.Nextafter(1024, 0), 1024, 1024.25} {
		t.Run(fmt.Sprintf("sigma=%.17g", sigma), func(t *testing.T) {
			for _, level := range []int{0, 1} {
				distribution := DiscreteGaussian{Sigma: sigma, Bound: 6 * sigma}
				actual := gaussianKarneyTestSampler(t, r, distribution, false).AtLevel(level).(*GaussianSampler)
				expected := gaussianKarneyTestSampler(t, r, distribution, false).AtLevel(level).(*GaussianSampler)
				if sigma < 1024 {
					expected.readCoeffs = expected.readWithoutReduction
				} else {
					expected.readCoeffs = expected.readKarney
				}
				require.Equal(t, expected.ReadNew(), actual.ReadNew())
			}
		})
	}
}

// TestGaussianKarney covers distribution, truncation, and sampler integration.
func TestGaussianKarney(t *testing.T) {
	t.Run("LargeSigma", testGaussianLargeSigma)
	t.Run("Integration", testGaussianIntegration)
	t.Run("Truncation", testGaussianTruncation)
}

// Reconstruct signed coefficients with CRT and check bounds, residues, low bits, and normalized moments.
func testGaussianLargeSigma(t *testing.T) {
	r, err := NewRing(1024, Qi60[:3])
	require.NoError(t, err)
	for _, sigma := range []float64{1024, 1024.25, 0x1p50, 0x1p64, 0x1p128} {
		t.Run(fmt.Sprintf("sigma=%g", sigma), func(t *testing.T) {
			sampler := gaussianKarneyTestSampler(t, r, DiscreteGaussian{Sigma: sigma, Bound: 6 * sigma}, false)
			coeffs := make([]*big.Int, r.N())
			for i := range coeffs {
				coeffs[i] = new(big.Int)
			}
			var bound, magnitude, residue big.Int
			new(big.Float).SetFloat64(6 * sigma).Int(&bound)
			var sum, squares float64
			var odd, negative, beyondUint64 bool
			const batches = 64
			for range batches {
				pol := sampler.ReadNew()
				r.PolyToBigintCentered(pol, 1, coeffs)
				for i, coefficient := range coeffs {
					magnitude.Abs(coefficient)
					require.LessOrEqual(t, magnitude.Cmp(&bound), 0)
					odd = odd || coefficient.Bit(0) != 0
					negative = negative || coefficient.Sign() < 0
					beyondUint64 = beyondUint64 || magnitude.BitLen() > 64
					for j, qi := range r.ModuliChain() {
						residue.Mod(coefficient, new(big.Int).SetUint64(qi))
						require.Less(t, pol.Coeffs[j][i], qi)
						require.Equal(t, residue.Uint64(), pol.Coeffs[j][i])
					}
					x, _ := new(big.Float).SetInt(coefficient).Float64()
					x /= sigma
					sum += x
					squares += x * x
				}
			}
			// For these scales, lattice effects and truncation at six sigma are negligible relative to these tolerances. The second raw moment is checked against one.
			count := float64(batches * r.N())
			require.InDelta(t, 0, sum/count, 0.06)
			require.InDelta(t, 1, squares/count, 0.1)
			require.True(t, odd, "low bits must not be lost at large sigma")
			require.True(t, negative)
			if sigma >= 0x1p64 {
				require.True(t, beyondUint64)
			}
		})
	}
}

// Fresh deterministic streams allow comparisons across sampler API operations.
func testGaussianIntegration(t *testing.T) {
	r, err := NewRing(1024, Qi60[:3])
	require.NoError(t, err)
	distribution := DiscreteGaussian{Sigma: 0x1p128, Bound: 0x1p131}
	sample := gaussianKarneyTestSampler(t, r, distribution, false).ReadNew()

	// Starting at q-1 exercises wraparound when a nonzero residue is added.
	t.Run("ReadAndAdd", func(t *testing.T) {
		pol := r.NewPoly()
		expected := r.NewPoly()
		for j, qi := range r.ModuliChain() {
			for i := range r.N() {
				pol.Coeffs[j][i] = qi - 1
				expected.Coeffs[j][i] = CRed(qi-1+sample.Coeffs[j][i], qi)
			}
		}
		gaussianKarneyTestSampler(t, r, distribution, false).ReadAndAdd(pol)
		require.Equal(t, expected, pol)
	})

	// Decoding Montgomery output must reproduce the ordinary representation.
	t.Run("Montgomery", func(t *testing.T) {
		pol := gaussianKarneyTestSampler(t, r, distribution, true).ReadNew()
		r.IMForm(pol, pol)
		require.Equal(t, sample, pol)
	})

	// Dropping moduli must not change the sampled coefficients modulo q0.
	t.Run("AtLevel", func(t *testing.T) {
		sampler := gaussianKarneyTestSampler(t, r, distribution, false).AtLevel(0)
		pol := sampler.ReadNew()
		require.Equal(t, sample.Coeffs[0], pol.Coeffs[0])
	})

	// Both an exact zero bound and a positive bound below one admit only zero.
	t.Run("ZeroBound", func(t *testing.T) {
		for _, bound := range []float64{0, 0.75} {
			distribution.Bound = bound
			pol := gaussianKarneyTestSampler(t, r, distribution, false).ReadNew()
			require.Equal(t, r.NewPoly(), pol)
		}
	})
}

// At sigma=1024.25, weights on {-1,0,1} are nearly equal. Check the floored
// support and detect gross sign/zero weighting errors, not tiny deviations.
func testGaussianTruncation(t *testing.T) {
	r, err := NewRing(1024, Qi60[:1])
	require.NoError(t, err)
	// A nonintegral bound must be floored, not rounded. With this sigma the
	// probabilities on {-1,0,1} are nearly equal, including the single zero.
	sampler := gaussianKarneyTestSampler(t, r, DiscreteGaussian{Sigma: 1024.25, Bound: 1.75}, false)
	var counts [3]int
	for range 8 {
		pol := sampler.ReadNew()
		for _, coefficient := range pol.Coeffs[0] {
			switch coefficient {
			case r.ModuliChain()[0] - 1:
				counts[0]++
			case 0:
				counts[1]++
			case 1:
				counts[2]++
			default:
				t.Fatalf("coefficient outside integer bound: %d", coefficient)
			}
		}
	}
	for _, count := range counts {
		require.InDelta(t, 1.0/3, float64(count)/float64(8*r.N()), 0.05)
	}
}

// BenchmarkGaussianKarney measures a Read into a reused 16,384-term polynomial
// over three RNS moduli; Bound=6*sigma and Montgomery encoding is disabled.
// Construction and output allocation are excluded; random-byte generation,
// per-Read setup, rejection sampling, and RNS conversion are included.
// ns/op, B/op, and allocs/op refer to a whole polynomial; ns/coeff additionally
// reports amortized time per coefficient.
func BenchmarkGaussianKarney(b *testing.B) {
	for _, exponent := range []int{10, 35, 50, 64, 128} {
		b.Run(fmt.Sprintf("sigma=2^%d", exponent), func(b *testing.B) {
			r, err := NewRing(1<<14, Qi60[:3])
			require.NoError(b, err)
			sigma := math.Ldexp(1, exponent)
			sampler := gaussianKarneyTestSampler(b, r, DiscreteGaussian{Sigma: sigma, Bound: 6 * sigma}, false)
			pol := r.NewPoly()
			b.ReportAllocs()
			b.ResetTimer()
			for range b.N {
				sampler.Read(pol)
			}
			b.StopTimer()
			b.ReportMetric(float64(b.Elapsed().Nanoseconds())/float64(b.N)/float64(r.N()), "ns/coeff")
		})
	}
}

// Karney proposes a coefficient using an offset chosen uniformly from
// [0, ceil(sigma)). Out-of-range draws must be retried rather than reduced modulo
// the range size: modular reduction would make some offsets more likely.
func TestKarneyUniformProposal(t *testing.T) {
	for _, tc := range []struct {
		sigma  float64
		digits []byte
		want   int64
	}{
		// A single possible offset needs no randomness.
		{1, nil, 0},
		// A range of 256 uses one byte; every byte is valid.
		{256, []byte{255}, 255},
		// A range of 257 needs nine bits, stored big-endian in two bytes.
		// 0x01ff = 511 is outside the range but 0x0100 = 256 is in the range
		{257, []byte{1, 255, 1, 0}, 256},
	} {
		t.Run(fmt.Sprintf("sigma=%g", tc.sigma), func(t *testing.T) {
			s := newKarneySampler(tc.sigma, 6*tc.sigma)
			random := gaussianRandomReader{buffer: tc.digits}
			require.Equal(t, tc.want, s.uniformProposal(&random).Int64())
			require.Equal(t, len(tc.digits), random.ptr)
		})
	}
}

// Each sampled signed integer is stored as residues modulo the ring moduli.
// Check the word-wise reduction against big.Int.Mod for positive and negative
// values near word boundaries, including values far wider than uint64.
func TestKarneyResidue(t *testing.T) {
	for _, modulus := range []uint64{1, 3, Qi60[0], 1<<63 + 1, ^uint64(0)} {
		m := new(big.Int).SetUint64(modulus)
		for _, exponent := range []uint{0, 32, 64, 128, 1024} {
			for _, offset := range []int64{-1, 0, 1} {
				var value, expected big.Int
				value.Lsh(big.NewInt(1), exponent)
				value.Add(&value, big.NewInt(offset))
				for range 2 {
					expected.Mod(&value, m)
					require.Equal(t, expected.Uint64(), karneyResidue(&value, modulus))
					value.Neg(&value)
				}
			}
		}
	}
}

// Acceptance decisions compare a uniform number U in [0,1) to an exact fraction.
// U is read lazily as base-256 digits: b0/256 + b1/256^2 + ... . Reading another
// digit only when needed avoids rounding the fraction or wasting random bytes.
func TestKarneyThreshold(t *testing.T) {
	for _, tc := range []struct {
		name                   string
		numerator, denominator int64
		digits                 []byte
		want                   bool
	}{
		// U < 0 is always false; U < 1 is always true. Neither needs a draw.
		{"Zero", 0, 1, nil, false}, {"One", 1, 1, nil, true},
		// 1/2 lies exactly between first-byte values 127 and 128.
		{"BelowHalf", 1, 2, []byte{127}, true}, {"AtHalf", 1, 2, []byte{128}, false},
		// 1/3 has repeating base-256 digit 85. The first two digits match;
		// the third digit decides whether U is below or above the threshold.
		{"BelowThird", 1, 3, []byte{85, 85, 84}, true},
		{"AboveThird", 1, 3, []byte{85, 85, 86}, false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var threshold karneyThreshold
			threshold.set(big.NewInt(tc.numerator), big.NewInt(tc.denominator))
			random := gaussianRandomReader{buffer: tc.digits}
			var uniform gaussianUniform
			require.Equal(t, tc.want, threshold.less(&random, &uniform))
			require.Equal(t, len(tc.digits), random.ptr)
		})
	}
}
