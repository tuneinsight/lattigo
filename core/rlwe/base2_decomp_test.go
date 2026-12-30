package rlwe_test

import (
	"math/bits"
	"testing"

	"github.com/stretchr/testify/require"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/bgv"
	"github.com/tuneinsight/lattigo/v6/utils"
)

func TestBaseTwoDecompositionUsesBitLength(t *testing.T) {
	// Q[0] = 696322049 (~2^29.375) has bits.Len64 = 30 while round(log2(Q[0])) = 29.
	// With BaseTwoDecomposition = 29, 1 digit covers only 29 bits and silently drops the top bit.
	params, err := bgv.NewParametersFromLiteral(bgv.ParametersLiteral{
		LogN:             10,
		Q:                []uint64{696322049, 536641537}, // 696322049 (30-bit), 2^29-229375 (29-bit)
		P:                []uint64{1073872897},
		PlaintextModulus: 65537,
	})
	require.NoError(t, err)
	require.Equal(t, 30, bits.Len64(params.Q()[0]))
	require.Equal(t, 29, params.LogQi()[0])
	require.Equal(t, 29, bits.Len64(params.Q()[1]))

	t.Run("VectorSizeMatchesBitLength", func(t *testing.T) {
		got := params.BaseTwoDecompositionVectorSize(params.MaxLevelQ(), 0, 29)
		// 30-bit prime requires ceil(30/29) = 2 digits; 29-bit prime requires ceil(29/29) = 1 digit.
		require.Equal(t, []int{2, 1}, got)

		// Also verify w = 15: ceil(30/15) = 2, ceil(29/15) = 2; w = 10: ceil(30/10) = 3, ceil(29/10) = 3.
		require.Equal(t, []int{2, 2}, params.BaseTwoDecompositionVectorSize(params.MaxLevelQ(), 0, 15))
		require.Equal(t, []int{3, 3}, params.BaseTwoDecompositionVectorSize(params.MaxLevelQ(), 0, 10))
		// When Base2Decomposition == 0 or levelP > 0, returns 1 for all primes.
		require.Equal(t, []int{1, 1}, params.BaseTwoDecompositionVectorSize(params.MaxLevelQ(), 0, 0))
		require.Equal(t, []int{1, 1}, params.BaseTwoDecompositionVectorSize(params.MaxLevelQ(), 1, 29))
	})

	t.Run("KeySwitchRotationWithTopBitPrime", func(t *testing.T) {
		kgen := rlwe.NewKeyGenerator(params)
		sk := kgen.GenSecretKeyNew()
		ecd := bgv.NewEncoder(params)
		enc := rlwe.NewEncryptor(params, sk)
		dec := rlwe.NewDecryptor(params, sk)

		evkParams := rlwe.EvaluationKeyParameters{
			LevelP:               utils.Pointy(0),
			BaseTwoDecomposition: utils.Pointy(29),
		}
		galEl := params.GaloisElementForColRotation(1)
		gk := kgen.GenGaloisKeyNew(galEl, sk, evkParams)
		eval := bgv.NewEvaluator(params, rlwe.NewMemEvaluationKeySet(nil, gk))

		slots := params.MaxSlots()
		input := make([]uint64, slots)
		for i := range input {
			input[i] = uint64((i*7 + 3) % int(params.PlaintextModulus()))
		}
		pt := bgv.NewPlaintext(params, params.MaxLevel())
		require.NoError(t, ecd.Encode(input, pt))

		// Run multiple fresh ciphertexts so residue coefficients >= 2^29 are guaranteed to appear.
		half := slots / 2
		expected := make([]uint64, slots)
		for i := 0; i < half; i++ {
			expected[i] = input[(i+1)%half]
			expected[half+i] = input[half+(i+1)%half]
		}
		got := make([]uint64, slots)
		for trial := 0; trial < 20; trial++ {
			ct, err := enc.EncryptNew(pt)
			require.NoError(t, err)
			rot, err := eval.RotateColumnsNew(ct, 1)
			require.NoError(t, err)
			require.NoError(t, ecd.Decode(dec.DecryptNew(rot), got))
			require.Equal(t, expected, got, "trial %d failed", trial)
		}
	})
}
