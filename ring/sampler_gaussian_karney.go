package ring

import (
	"io"
	"math/big"
	"math/bits"
)

// readKarney implements Algorithm D in Karney's "Sampling exactly from the
// normal distribution".
// Rational comparisons preserve the supplied float64 sigma exactly. Truncation
// is applied before the final acceptance step to avoid unnecessary work.
func (g *GaussianSampler) readKarney(pol Poly, f func(a, b, c uint64) uint64, buff []byte) {
	r := g.baseRing
	moduli := r.ModuliChain()[:r.level+1]
	random := gaussianRandomReader{reader: g.prng, buffer: buff}
	sampler := newKarneySampler(g.xe.Sigma, g.xe.Bound)
	var coefficient big.Int
	for i := range r.N() {
		sampler.sample(&random, &coefficient)
		for j, qi := range moduli {
			residue := karneyResidue(&coefficient, qi)
			pol.Coeffs[j][i] = f(pol.Coeffs[j][i], residue, qi)
		}
	}
}

// karneySampler holds exact parameters and reusable scratch integers for one
// readKarney call. The proposal fraction represents x as fraction/numerator.
// This state must not be copied after use or shared between concurrent samples.
type karneySampler struct {
	// Exact parameters: sigma = numerator/denominator = A/B.
	numerator     big.Int // A: sigma numerator and denominator of the proposal fraction x.
	denominator   big.Int // B: sigma denominator, used in proposal construction.
	proposalCount big.Int // ceil(sigma): number of possible integer offsets j.
	bound         big.Int // floor(Bound): maximum allowed coefficient magnitude.
	one, two      big.Int // Reusable integer constants 1 and 2.

	// Proposal state and arithmetic scratch, reused across samples.
	k         big.Int // Nonnegative index proposed in D1 and retained by D2.
	trials    big.Int // Remaining D2/D7 trials when their counts do not fit uint64.
	integer   big.Int // Proposed magnitude i = ceil(sigma*k)+j.
	fraction  big.Int // B*i-A*k: integer numerator of x = i/sigma-k, not x itself.
	remainder big.Int // Division remainder for ceilings, later reused for the product A*k.

	// D7's acceptance gate is gateNumerator/gateDenominator.
	gateNumerator   big.Int         // 2*k*A+fraction.
	gateDenominator big.Int         // (2*k+2)*A.
	x               karneyThreshold // Exact comparison state for fraction/A.
	gate            karneyThreshold // Exact comparison state for the D7 gate.

	// Uniform-offset storage reused to avoid allocating on each draw.
	proposal      big.Int // Candidate offset j, holds proposalCount-1 during initialization.
	proposalBytes []byte  // Big-endian random bytes encoding the candidate offset.
	proposalMask  byte    // Mask removing unused high bits from the first proposal byte.
}

// newKarneySampler preserves the supplied float64 sigma as an exact rational,
// computes ceil(sigma) proposal choices, and floors the nonnegative bound.
// Parameters have already been validated by initReadCoeffs.
func newKarneySampler(sigma, bound float64) (s karneySampler) {
	rational := new(big.Rat).SetFloat64(sigma)
	s.numerator.Set(rational.Num())
	s.denominator.Set(rational.Denom())
	s.one.SetInt64(1)
	s.two.SetInt64(2)
	new(big.Float).SetFloat64(bound).Int(&s.bound)
	s.proposalCount.QuoRem(&s.numerator, &s.denominator, &s.remainder)
	if s.remainder.Sign() != 0 {
		s.proposalCount.Add(&s.proposalCount, &s.one)
	}
	// Using count-1 avoids wasting half the draws when count is a power of two.
	s.proposal.Sub(&s.proposalCount, &s.one)
	bits := s.proposal.BitLen()
	s.proposalBytes = make([]byte, (bits+7)/8)
	if bits != 0 {
		// Exclude unused bits to reduce out-of-range draws.
		s.proposalMask = byte(0xff >> ((8 - bits%8) % 8))
	}
	return
}

// uniformProposal draws the offset j used in D4, uniformly below proposalCount.
// The result is reused, so callers must consume it before the next draw.
func (s *karneySampler) uniformProposal(random *gaussianRandomReader) *big.Int {
	if len(s.proposalBytes) == 0 {
		return s.proposal.SetInt64(0)
	}
	for {
		if _, err := io.ReadFull(random, s.proposalBytes); err != nil {
			panic(err)
		}
		s.proposalBytes[0] &= s.proposalMask
		s.proposal.SetBytes(s.proposalBytes)
		if s.proposal.Cmp(&s.proposalCount) < 0 {
			return &s.proposal
		}
	}
}

// sample runs Algorithm D for a centered Gaussian, conditioned on the bound.
// Rejections restart at D1. The bound check is an additional truncation step,
// not part of Karney's original algorithm.
func (s *karneySampler) sample(random *gaussianRandomReader, coefficient *big.Int) {
	if s.bound.Sign() == 0 {
		coefficient.SetInt64(0)
		return
	}
	for {
		s.stepD1(random)
		if !s.stepD2(random) {
			continue
		}
		negative := random.digit()&1 != 0
		s.stepD4(random)
		if !s.stepsD5D6(negative) || s.integer.Cmp(&s.bound) > 0 {
			continue
		}
		if !s.stepD7(random) {
			continue
		}
		coefficient.Set(&s.integer)
		if negative {
			coefficient.Neg(coefficient)
		}
		return
	}
}

// stepD1 counts consecutive successful Algorithm H trials to propose k >= 0.
func (s *karneySampler) stepD1(random *gaussianRandomReader) {
	var k uint64
	for gaussianHalfExponential(random) {
		// if we exceed 64-bits precision then use big int for k
		if k == ^uint64(0) {
			s.k.SetUint64(k)
			s.k.Add(&s.k, &s.one)
			for gaussianHalfExponential(random) {
				s.k.Add(&s.k, &s.one)
			}
			return
		}
		k++
	}
	s.k.SetUint64(k)
}

// stepD2 retains k with probability exp(-k*(k-1)/2), using k*(k-1)
// independent Algorithm H trials. Together D1-D2 give weights exp(-k*k/2).
func (s *karneySampler) stepD2(random *gaussianRandomReader) bool {
	// if k fits into uint64 then use 64-bit operations
	if s.k.IsUint64() {
		k := s.k.Uint64()
		if k < 2 {
			return true
		}
		hi, trials := bits.Mul64(k, k-1)
		if hi == 0 {
			for ; trials > 0; trials-- {
				if !gaussianHalfExponential(random) {
					return false
				}
			}
			return true
		}
	}
	s.trials.Sub(&s.k, &s.one)
	s.trials.Mul(&s.trials, &s.k)
	for s.trials.Sign() > 0 {
		if !gaussianHalfExponential(random) {
			return false
		}
		s.trials.Sub(&s.trials, &s.one)
	}
	return true
}

// stepD4 proposes integer = ceil(sigma*k)+j for uniform j < ceil(sigma).
// It computes x = integer/sigma-k as fraction/numerator, without rounding
// or rational normalization.
func (s *karneySampler) stepD4(random *gaussianRandomReader) {
	s.integer.Mul(&s.numerator, &s.k)
	s.integer.QuoRem(&s.integer, &s.denominator, &s.remainder)
	if s.remainder.Sign() != 0 {
		s.integer.Add(&s.integer, &s.one)
	}
	s.integer.Add(&s.integer, s.uniformProposal(random))
	s.fraction.Mul(&s.denominator, &s.integer)
	s.remainder.Mul(&s.numerator, &s.k)
	s.fraction.Sub(&s.fraction, &s.remainder)
}

// stepsD5D6 rejects x >= 1 and the duplicate negative representation of zero.
func (s *karneySampler) stepsD5D6(negative bool) bool {
	if s.fraction.Cmp(&s.numerator) >= 0 {
		return false
	}
	return !(negative && s.k.Sign() == 0 && s.fraction.Sign() == 0)
}

// stepD7 performs k+1 Algorithm B trials as in Karney's D7.
// With sigma=A/B, numerator=A and fraction=B*i-A*k encode x=i/sigma-k exactly as x=fraction/numerator.
// The gate (2*k+x)/(2*k+2) is encoded as (2*k*A+fraction)/((2*k+2)*A).
// Each trial accepts with probability exp(-x*gate), giving combined acceptance probability exp(-x*(2*k+x)/2).
func (s *karneySampler) stepD7(random *gaussianRandomReader) bool {
	s.gateNumerator.Mul(&s.k, &s.two)
	s.gateDenominator.Add(&s.gateNumerator, &s.two)
	s.gateNumerator.Mul(&s.gateNumerator, &s.numerator)
	s.gateNumerator.Add(&s.gateNumerator, &s.fraction)
	s.gateDenominator.Mul(&s.gateDenominator, &s.numerator)
	s.x.set(&s.fraction, &s.numerator)
	s.gate.set(&s.gateNumerator, &s.gateDenominator)

	// if k fits into uint64 then use 64-bit operations
	if s.k.IsUint64() && s.k.Uint64() != ^uint64(0) {
		for trials := s.k.Uint64() + 1; trials > 0; trials-- {
			if !s.exponentialTrial(random) {
				return false
			}
		}
		return true
	}

	s.trials.Add(&s.k, &s.one)
	for s.trials.Sign() > 0 {
		if !s.exponentialTrial(random) {
			return false
		}
		s.trials.Sub(&s.trials, &s.one)
	}
	return true
}

// gaussianUniform draws digits only as needed to decide a comparison.
// Keeping the first digit in the struct avoids allocation for most comparisons.
type gaussianUniform struct {
	first       byte
	initialized bool
	tail        []byte
}

// digit returns the indexed base-256 digit, drawing and caching missing digits.
func (u *gaussianUniform) digit(random *gaussianRandomReader, index int) byte {
	if !u.initialized {
		u.first = random.digit()
		u.initialized = true
	}
	if index == 0 {
		return u.first
	}
	for len(u.tail) < index {
		u.tail = append(u.tail, random.digit())
	}
	return u.tail[index-1]
}

// less compares two uniform numbers exactly, reading more digits only on ties.
func (u *gaussianUniform) less(random *gaussianRandomReader, v *gaussianUniform) bool {
	for index := 0; ; index++ {
		a, b := u.digit(random, index), v.digit(random, index)
		if a != b {
			return a < b
		}
	}
}

// gaussianHalfExponential implements Karney's Algorithm H: Bernoulli(exp(-1/2)).
func gaussianHalfExponential(random *gaussianRandomReader) bool {
	even := true
	var previous gaussianUniform
	for {
		var next gaussianUniform
		if !previous.initialized {
			// The threshold 1/2 falls exactly between first-byte values 127 and 128.
			if next.digit(random, 0) >= 128 {
				return even
			}
		} else if !next.less(random, &previous) {
			return even
		}
		previous = next
		even = !even
	}
}

// karneyResidue reduces the absolute magnitude word-wise without temporary integers
func karneyResidue(coefficient *big.Int, modulus uint64) (residue uint64) {
	words := coefficient.Bits()
	for i := len(words) - 1; i >= 0; i-- {
		if bits.UintSize == 64 {
			// residue < modulus ensures Div64 cannot overflow.
			_, residue = bits.Div64(residue, uint64(words[i]), modulus)
		} else {
			_, residue = bits.Div64(residue>>32, residue<<32|uint64(words[i]), modulus)
		}
	}
	if coefficient.Sign() < 0 && residue != 0 {
		residue = modulus - residue
	}
	return
}

// karneyThreshold reuses exact-comparison scratch across trials.
type karneyThreshold struct {
	numerator, denominator *big.Int
	remaining, product     big.Int
}

// set stores the exact threshold by reference, callers must keep its operands
// unchanged while comparisons are in progress.
func (t *karneyThreshold) set(numerator, denominator *big.Int) {
	t.numerator, t.denominator = numerator, denominator
}

// less tests u < numerator/denominator without rounding, refining tied prefixes
// one random digit at a time and reusing integer scratch.
func (t *karneyThreshold) less(random *gaussianRandomReader, u *gaussianUniform) bool {
	t.remaining.Set(t.numerator)
	for index := 0; ; index++ {
		if t.remaining.Sign() <= 0 {
			return false
		}
		if t.remaining.Cmp(t.denominator) >= 0 {
			return true
		}
		t.product.SetUint64(uint64(u.digit(random, index)))
		t.product.Mul(&t.product, t.denominator)
		t.remaining.Lsh(&t.remaining, 8)
		t.remaining.Sub(&t.remaining, &t.product)
	}
}

// exponentialTrial implements Algorithm B with reusable exact threshold scratch.
func (s *karneySampler) exponentialTrial(random *gaussianRandomReader) bool {
	even := true
	var previous gaussianUniform
	for {
		var next gaussianUniform
		if !previous.initialized {
			if !s.x.less(random, &next) {
				return even
			}
		} else if !next.less(random, &previous) {
			return even
		}
		var gate gaussianUniform
		if !s.gate.less(random, &gate) {
			return even
		}
		previous = next
		even = !even
	}
}

// gaussianRandomReader shares a buffered stream between uniform integers and signs.
type gaussianRandomReader struct {
	reader io.Reader
	buffer []byte
	ptr    int
}

// Read fills p from the shared byte stream, refilling the buffer as needed.
func (r *gaussianRandomReader) Read(p []byte) (n int, err error) {
	for n < len(p) {
		if r.ptr == len(r.buffer) {
			if _, err = io.ReadFull(r.reader, r.buffer); err != nil {
				return
			}
			r.ptr = 0
		}
		count := copy(p[n:], r.buffer[r.ptr:])
		r.ptr += count
		n += count
	}
	return
}

// digit consumes one buffered byte, refilling as needed and panicking on errors.
func (r *gaussianRandomReader) digit() byte {
	if r.ptr == len(r.buffer) {
		if _, err := io.ReadFull(r.reader, r.buffer); err != nil {
			panic(err)
		}
		r.ptr = 0
	}
	digit := r.buffer[r.ptr]
	r.ptr++
	return digit
}
