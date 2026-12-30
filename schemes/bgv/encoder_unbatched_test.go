package bgv_test

import (
	"testing"

	"github.com/stretchr/testify/require"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/bgv"
)

func TestEncoderDecodeInt64UnbatchedFullN(t *testing.T) {
	// LogN = 10 -> N = 1024, PlaintextModulus = 257 -> RingT().N() = 128 < N.
	params, err := bgv.NewParametersFromLiteral(bgv.ParametersLiteral{
		LogN:             10,
		LogQ:             []int{45, 45},
		PlaintextModulus: 257,
	})
	require.NoError(t, err)
	require.Less(t, params.RingT().N(), params.N())

	ecd := bgv.NewEncoder(params)
	modulus := int64(params.PlaintextModulus())
	half := modulus >> 1

	input := make([]int64, params.N())
	for i := range input {
		// Cover full centered range [-(T+1)/2, (T-1)/2 - 1] = [-129, 127] including indices >= RingT().N().
		input[i] = int64(i%int(modulus)) - (half + 1)
	}

	for _, tc := range []struct {
		name  string
		level int
		scale uint64
	}{
		{name: "MaxLevel/UnitScale", level: params.MaxLevel(), scale: 1},
		{name: "Level0/UnitScale", level: 0, scale: 1},
		{name: "MaxLevel/NonUnitScale", level: params.MaxLevel(), scale: 7},
	} {
		t.Run(tc.name, func(t *testing.T) {
			pt := bgv.NewPlaintext(params, tc.level)
			pt.IsBatched = false
			pt.Scale = rlwe.NewScale(tc.scale)

			require.NoError(t, ecd.Encode(input, pt))

			outI64 := make([]int64, params.N())
			require.NoError(t, ecd.Decode(pt, outI64))
			require.Equal(t, input, outI64)

			// Verify parity with []uint64 decoding across all N coefficients.
			outU64 := make([]uint64, params.N())
			require.NoError(t, ecd.Decode(pt, outU64))
			for i := 0; i < params.N(); i++ {
				v := int64(outU64[i])
				if v >= half {
					v -= modulus
				}
				require.Equal(t, v, outI64[i], "mismatch at coeff %d", i)
			}

			// Match []uint64 copy(values, ...) semantics: shorter output slices (both < RingT().N() and > RingT().N()) decode their prefix without panicking.
			for _, shortLen := range []int{32, params.RingT().N() + 17} {
				shortOut := make([]int64, shortLen)
				require.NoError(t, ecd.Decode(pt, shortOut))
				require.Equal(t, input[:shortLen], shortOut)
			}
		})
	}
}
