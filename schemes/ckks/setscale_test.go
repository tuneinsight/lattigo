package ckks_test

import (
	"math"
	"math/big"
	"testing"

	"github.com/stretchr/testify/require"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

func TestEvaluatorSetScale(t *testing.T) {
	params, err := ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
		LogN:            11,
		LogQ:            []int{55, 45, 45, 45, 45},
		LogP:            []int{55},
		LogDefaultScale: 45,
	})
	require.NoError(t, err)

	kgen := rlwe.NewKeyGenerator(params)
	sk, pk := kgen.GenKeyPairNew()
	rlk := kgen.GenRelinearizationKeyNew(sk)
	ecd := ckks.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, pk)
	dec := rlwe.NewDecryptor(params, sk)
	eval := ckks.NewEvaluator(params, rlwe.NewMemEvaluationKeySet(rlk))

	v1 := []float64{10, 20, 30, 40}
	v2 := []float64{3, 4, 5, 6}
	expectedProd := []float64{30, 80, 150, 240}

	pt1 := ckks.NewPlaintext(params, params.MaxLevel())
	pt2 := ckks.NewPlaintext(params, params.MaxLevel())
	require.NoError(t, ecd.Encode(v1, pt1))
	require.NoError(t, ecd.Encode(v2, pt2))
	ct1, err := enc.EncryptNew(pt1)
	require.NoError(t, err)
	ct2, err := enc.EncryptNew(pt2)
	require.NoError(t, err)

	decodePrefix := func(t *testing.T, ct *rlwe.Ciphertext, want []float64, tol float64) {
		t.Helper()
		got := make([]float64, len(want))
		require.NoError(t, ecd.Decode(dec.DecryptNew(ct), got))
		for i := range want {
			require.InDelta(t, want[i], got[i], tol, "slot %d", i)
		}
	}

	t.Run("RelinearizedProductToDefaultScale", func(t *testing.T) {
		prod, err := eval.MulRelinNew(ct1, ct2)
		require.NoError(t, err)
		require.NoError(t, eval.SetScale(prod, params.DefaultScale()))
		require.Equal(t, 0, prod.Scale.Cmp(params.DefaultScale()))
		decodePrefix(t, prod, expectedProd, 1e-4)
	})

	t.Run("RelinearizedProductToRescaledExactScale", func(t *testing.T) {
		prod, err := eval.MulRelinNew(ct1, ct2)
		require.NoError(t, err)
		ref := prod.CopyNew()
		require.NoError(t, eval.Rescale(ref, ref))

		// Target equals the exact scale after a single rescale -> consumes only 1 level.
		require.NoError(t, eval.SetScale(prod, ref.Scale))
		require.Equal(t, ref.Level(), prod.Level())
		require.Equal(t, 0, prod.Scale.Cmp(ref.Scale))
		decodePrefix(t, prod, expectedProd, 1e-4)
	})

	t.Run("IntegerScaleUpNoLevelConsumed", func(t *testing.T) {
		ct := ct1.CopyNew()
		target := rlwe.NewScale(1 << 48)
		require.NoError(t, eval.SetScale(ct, target))
		require.Equal(t, ct1.Level(), ct.Level())
		require.Equal(t, 0, ct.Scale.Cmp(target))
		decodePrefix(t, ct, v1, 1e-4)
	})

	t.Run("NonIntegerScaleUpOver2x", func(t *testing.T) {
		// ratio = 2^1.5 (~2.828 > 2): previously RescaleTo skipped rescaling completely.
		ct := ct1.CopyNew()
		targetFlo := new(big.Float).SetPrec(128).SetFloat64(math.Pow(2, 46.5))
		target := rlwe.NewScale(targetFlo)
		require.NoError(t, eval.SetScale(ct, target))
		require.Equal(t, ct1.Level()-1, ct.Level())
		require.Equal(t, 0, ct.Scale.Cmp(target))
		decodePrefix(t, ct, v1, 1e-4)
	})

	t.Run("NonIntegerScaleDown", func(t *testing.T) {
		ct := ct1.CopyNew()
		target := rlwe.NewScale(1 << 43)
		require.NoError(t, eval.SetScale(ct, target))
		require.Equal(t, ct1.Level()-1, ct.Level())
		require.Equal(t, 0, ct.Scale.Cmp(target))
		decodePrefix(t, ct, v1, 1e-4)
	})

	t.Run("SameScaleNoOp", func(t *testing.T) {
		ct := ct1.CopyNew()
		require.NoError(t, eval.SetScale(ct, ct.Scale))
		require.Equal(t, ct1.Level(), ct.Level())
		decodePrefix(t, ct, v1, 1e-4)
	})

	t.Run("LevelTooLowLeavesCiphertextUnchanged", func(t *testing.T) {
		prod, err := eval.MulRelinNew(ct1, ct2)
		require.NoError(t, err)
		eval.DropLevel(prod, prod.Level()-1) // Level 1: 1 rescale leaves level 0, insufficient for ratio adjustment.
		origLevel := prod.Level()
		origScale := prod.Scale

		require.Error(t, eval.SetScale(prod, params.DefaultScale()))
		require.Equal(t, origLevel, prod.Level())
		require.Equal(t, 0, prod.Scale.Cmp(origScale))
		decodePrefix(t, prod, expectedProd, 1e-4)
	})

	t.Run("InvalidInputs", func(t *testing.T) {
		require.Error(t, eval.SetScale(nil, params.DefaultScale()))

		ct := ct1.CopyNew()
		require.Error(t, eval.SetScale(ct, rlwe.NewScale(0)))

		ctLvl0 := ct1.CopyNew()
		eval.DropLevel(ctLvl0, ctLvl0.Level())
		require.Error(t, eval.SetScale(ctLvl0, rlwe.NewScale(1<<43)))
	})

	t.Run("MultiLevelScaleDownCube", func(t *testing.T) {
		p2, err := eval.MulRelinNew(ct1, ct1)
		require.NoError(t, err)
		p3, err := eval.MulRelinNew(p2, ct1)
		require.NoError(t, err)
		require.NoError(t, eval.SetScale(p3, params.DefaultScale()))
		require.Equal(t, 0, p3.Scale.Cmp(params.DefaultScale()))
		wantCube := []float64{1000, 8000, 27000, 64000}
		decodePrefix(t, p3, wantCube, 1e-2)
	})

	t.Run("LargeNonIntegerScaleUp", func(t *testing.T) {
		for _, factor := range []float64{100.5, float64(1<<20) + 0.5} {
			ct := ct1.CopyNew()
			targetFlo := new(big.Float).SetPrec(128).Mul(&ct.Scale.Value, big.NewFloat(factor))
			target := rlwe.NewScale(targetFlo)
			require.NoError(t, eval.SetScale(ct, target))
			require.Equal(t, ct1.Level()-1, ct.Level())
			require.Equal(t, 0, ct.Scale.Cmp(target))
			decodePrefix(t, ct, v1, 1e-4)
		}
	})

	t.Run("MultiLevelPerRescaling", func(t *testing.T) {
		hiParams, err := ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
			LogN:            11,
			LogQ:            []int{60, 40, 40, 40, 40, 40, 40},
			LogP:            []int{60},
			LogDefaultScale: 80,
		})
		require.NoError(t, err)
		require.Equal(t, 2, hiParams.LevelsConsumedPerRescaling())

		hiKgen := rlwe.NewKeyGenerator(hiParams)
		hiSk, hiPk := hiKgen.GenKeyPairNew()
		hiRlk := hiKgen.GenRelinearizationKeyNew(hiSk)
		hiEcd := ckks.NewEncoder(hiParams)
		hiEnc := rlwe.NewEncryptor(hiParams, hiPk)
		hiDec := rlwe.NewDecryptor(hiParams, hiSk)
		hiEval := ckks.NewEvaluator(hiParams, rlwe.NewMemEvaluationKeySet(hiRlk))

		hpt1 := ckks.NewPlaintext(hiParams, hiParams.MaxLevel())
		hpt2 := ckks.NewPlaintext(hiParams, hiParams.MaxLevel())
		require.NoError(t, hiEcd.Encode(v1, hpt1))
		require.NoError(t, hiEcd.Encode(v2, hpt2))
		hct1, err := hiEnc.EncryptNew(hpt1)
		require.NoError(t, err)
		hct2, err := hiEnc.EncryptNew(hpt2)
		require.NoError(t, err)

		prod, err := hiEval.MulRelinNew(hct1, hct2)
		require.NoError(t, err)
		require.NoError(t, hiEval.SetScale(prod, hiParams.DefaultScale()))
		require.Equal(t, 0, prod.Scale.Cmp(hiParams.DefaultScale()))

		got := make([]float64, len(expectedProd))
		require.NoError(t, hiEcd.Decode(hiDec.DecryptNew(prod), got))
		for i := range expectedProd {
			require.InDelta(t, expectedProd[i], got[i], 1e-6, "slot %d", i)
		}

		// Non-integer scale-up (> 2x) under LevelsConsumedPerRescaling == 2.
		ctUp := hct1.CopyNew()
		targetUp := rlwe.NewScale(new(big.Float).SetPrec(128).Mul(&ctUp.Scale.Value, big.NewFloat(2.75)))
		require.NoError(t, hiEval.SetScale(ctUp, targetUp))
		require.Equal(t, hct1.Level()-2, ctUp.Level())
		require.Equal(t, 0, ctUp.Scale.Cmp(targetUp))
		gotUp := make([]float64, len(v1))
		require.NoError(t, hiEcd.Decode(hiDec.DecryptNew(ctUp), gotUp))
		for i := range v1 {
			require.InDelta(t, v1[i], gotUp[i], 1e-6, "slot %d", i)
		}
	})
}
