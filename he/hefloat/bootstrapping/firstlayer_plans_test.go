package bootstrapping

import (
	"fmt"
	"os"
	"strconv"
	"testing"
	"time"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils/sampling"
	"github.com/stretchr/testify/require"
)

// TestFirstLayerPlans compares the three ways of evaluating the first CoeffsToSlots linear
// transformation:
//
//	standard      key switch first (hoisted decomposition), plaintext multiplication after
//	              it, then a separate rescale;
//	OverModRaise  [35]: plaintext multiplication and the main-chain rescale before the key
//	              switch, consuming the prime that ModRaise added; ordinary hybrid switch,
//	              so the decomposition cannot be hoisted;
//	ours          compact AKS + aggregated hybrid key switching (the artifact's scenario 1).
//
// The extra prime that the first layer's rescale consumes is encoded in the parameter set:
// the baseline uses DefaultParametersDense (14 Q primes), OverModRaise and ours use
// DefaultParametersDenseLCR (15 Q primes, i.e. Q_{L+1}).
func TestFirstLayerPlans(t *testing.T) {

	logSlots := 15
	if v, ok := os.LookupEnv("OMR_LOGSLOTS"); ok {
		n, err := strconv.Atoi(v)
		require.NoError(t, err)
		logSlots = n
	}

	plans := []struct {
		name         string
		compactAKS   bool
		overModRaise bool
	}{
		{"standard      ", false, false},
		{"OverModRaise  ", false, true},
		{"ours(sc.1)    ", true, false},
	}

	const reps = 5

	for _, pl := range plans {

		paramsLits := DefaultParametersDense[0] // parameter set I
		if pl.overModRaise || pl.compactAKS {
			paramsLits = DefaultParametersDenseLCR[0] // one extra main-chain prime = the buffer
		}

		params, err := hefloat.NewParametersFromLiteral(paramsLits.SchemeParams)
		require.NoError(t, err)

		btpParamsLit := paramsLits.ToParametersLiteral()
		btpParamsLit.LogSlots = logSlots
		btpParamsLit.CompactAKS = pl.compactAKS
		btpParamsLit.AggregatedSecondLevel = pl.compactAKS
		btpParamsLit.OverModRaise = pl.overModRaise

		btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
		require.NoError(t, err)

		bp := btpParams.BootstrappingParameters

		sk := rlwe.NewKeyGenerator(bp).GenSecretKeyNew()
		btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
		require.NoError(t, err)

		ev, err := NewEvaluator(btpParams, btpKeys)
		require.NoError(t, err)

		ecd := hefloat.NewEncoder(params)
		enc := rlwe.NewEncryptor(params, sk)

		r := sampling.NewSource([32]byte{1})
		values := make([]complex128, 1<<logSlots)
		for i := range values {
			values[i] = r.Complex128(-1-1i, 1+1i)
		}

		pt := hefloat.NewPlaintext(params, 0)
		pt.LogDimensions = ring.Dimensions{Rows: 0, Cols: logSlots}
		require.NoError(t, ecd.Encode(values, pt))

		ct0 := hefloat.NewCiphertext(params, 1, 0)
		require.NoError(t, enc.Encrypt(pt, ct0))

		in, _, err := ev.ScaleDown(ct0)
		require.NoError(t, err)
		in, err = ev.ModUp(in)
		require.NoError(t, err)

		dft := ev.C2SDFTMatrix
		M := dft.Matrices[0]

		best := time.Duration(1) << 62
		firstOut := -1
		for i := 0; i < reps; i++ {
			out := hefloat.NewCiphertext(bp, 1, max(M.LevelQ-1, 0))
			start := time.Now()
			switch {
			case pl.compactAKS:
				err = ev.LinearTransformationEvaluator.EvaluateGHS(in, M, ev.HoistingBuffer, ev.CompactAKSEvks, out)
			case pl.overModRaise:
				err = ev.LinearTransformationEvaluator.EvaluateOverModRaise(in, M, ev.HoistingBuffer, out)
			default:
				err = ev.LinearTransformationEvaluator.Evaluate(in, M, ev.HoistingBuffer, out)
				if err == nil {
					err = ev.Rescale(out, out)
				}
			}
			require.NoError(t, err)
			if d := time.Since(start); d < best {
				best, firstOut = d, out.Level()
			}
		}

		bestCtS := time.Duration(1) << 62
		for i := 0; i < reps; i++ {
			ctR := hefloat.NewCiphertext(bp, 1, in.Level())
			ctI := hefloat.NewCiphertext(bp, 1, in.Level())
			start := time.Now()
			ev.CoeffsToSlotsNoNew(in, ctR, ctI)
			if d := time.Since(start); d < bestCtS {
				bestCtS = d
			}
		}

		fmt.Printf("\n%s logN'=%2d  residual_levels=%2d  btpChain=%2d  nMatrices=%d  depths=%v  firstLT_levelIn=%2d\n",
			pl.name, logSlots, len(paramsLits.SchemeParams.LogQ), bp.MaxLevel()+1, len(dft.Matrices), dft.Levels, in.Level())
		for i, m := range dft.Matrices {
			fmt.Printf("    M%d: diagonals=%2d  depth=%d  LevelQ=%2d  GiantStep=%d\n",
				i, len(m.Vec), dft.Levels[i], m.LevelQ, m.GiantStep)
		}
		fmt.Printf("    firstLT=%.3fs (levelOut=%2d)   wholeCtS=%.3fs\n", best.Seconds(), firstOut, bestCtS.Seconds())
	}
}
