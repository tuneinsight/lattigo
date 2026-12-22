package bignum

import (
	"math"
	"math/big"
	"testing"

	"github.com/stretchr/testify/require"
)

// test vectors for function DivRound
type argDivRound struct {
	x, y, want *big.Int
}

var divRoundVec = []argDivRound{
	{NewInt(0), NewInt(1), NewInt(0)},
	{NewInt(1), NewInt(2), NewInt(1)},
	{NewInt(5), NewInt(2), NewInt(3)},
	{NewInt(5), NewInt(3), NewInt(2)},
	{NewInt(5), NewInt(-2), NewInt(-3)},
	{NewInt(-5), NewInt(2), NewInt(-3)},
	{NewInt(-5), NewInt(-2), NewInt(3)},
	{NewInt(987654321), NewInt(123456789), NewInt(8)},
	{NewInt(-987654320), NewInt(123456789), NewInt(-8)},
	{NewInt(-121932631112635269), NewInt(-987654321), NewInt(123456789)},
	{NewInt("123456789123456789123456789123456789"), NewInt(123456789), NewInt("1000000001000000001000000001")},
	{NewInt("987654321987654321987654321987654321"), NewInt("123456789123456789123456789123456789"), NewInt(8)},
	{NewInt("-987654321987654321987654321987654321"), NewInt("-123456789123456789123456789123456789"), NewInt(8)},
}

func TestDivRound(t *testing.T) {
	z := new(big.Int)
	for i, testPair := range divRoundVec {
		DivRound(testPair.x, testPair.y, z)
		require.Zerof(t, z.Cmp(testPair.want), "Error DivRound test pair %v", i)
	}
}

func BenchmarkDivRound(b *testing.B) {
	z := new(big.Int)
	x := NewInt("123456789123456789123456789123456789")
	y := NewInt("987654321987654321987654321987654321")
	for i := 0; i < b.N; i++ {
		DivRound(x, y, z)
	}
}

func BenchmarkDivRoundDebug(b *testing.B) {
	y := int64(123456789)
	x := int64(987654321)
	for i := 0; i < b.N; i++ {
		x = int64(math.Round(float64(x / y)))
	}
}

func TestMonomialEval(t *testing.T) {
	tests := []struct {
		name string
		x    float64
		poly []float64
		want float64
	}{
		{"constant", 3, []float64{5}, 5},
		{"linear", 3, []float64{1, 2}, 7},
		{"quadratic", 2, []float64{1, 2, 3}, 17},
	}

	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			poly := make([]*big.Float, len(tc.poly))
			for i, c := range tc.poly {
				poly[i] = NewFloat(c, 128)
			}
			got, _ := MonomialEval(NewFloat(tc.x, 128), poly).Float64()
			require.Equal(t, tc.want, got)
		})
	}

	require.Panics(t, func() { MonomialEval(NewFloat(1, 128), nil) })
}
