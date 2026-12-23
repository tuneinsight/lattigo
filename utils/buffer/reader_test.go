package buffer

import (
	"io"
	"testing"

	"github.com/stretchr/testify/require"
)

func TestReadSliceTruncated(t *testing.T) {
	// 20 bytes cannot fill 3 uint64, 5 uint32 + 1, nor 11 uint16.
	data := make([]byte, 20)
	t.Run("Uint64", func(t *testing.T) {
		_, err := ReadUint64Slice(NewBuffer(append([]byte{}, data...)), make([]uint64, 3))
		require.Error(t, err)
	})
	t.Run("Uint32", func(t *testing.T) {
		_, err := ReadUint32Slice(NewBuffer(append([]byte{}, data...)), make([]uint32, 6))
		require.Error(t, err)
	})
	t.Run("Uint16", func(t *testing.T) {
		_, err := ReadUint16Slice(NewBuffer(append([]byte{}, data...)), make([]uint16, 11))
		require.Error(t, err)
	})
	t.Run("Empty", func(t *testing.T) {
		_, err := ReadUint64Slice(NewBuffer(nil), make([]uint64, 1))
		require.Error(t, err)
		_, err = ReadUint16Slice(NewBuffer([]byte{1}), make([]uint16, 1))
		require.Error(t, err)
		require.NotEqual(t, nil, io.ErrUnexpectedEOF)
	})
}
