package bootstrapping

import (
	"flag"
	"fmt"
	"math"
	"os"
	"strings"
	"testing"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils"
	"github.com/Pro7ech/lattigo/utils/buffer"
	"github.com/Pro7ech/lattigo/utils/sampling"

	"github.com/stretchr/testify/require"
)

var flagLongTest = flag.Bool("long", false, "run the long test suite (all parameters + secure bootstrapping). Overrides -short and requires -timeout=0.")
var printPrecisionStats = flag.Bool("print-precision", true, "print precision stats")

func TestParametersMarshalling(t *testing.T) {
	paramsLit := NewParametersLiteral()
	buffer.RequireSerializerCorrect(t, &paramsLit)
}

func TestAccuracy(t *testing.T) {
	compactAKS := true
	aggregatedSecond := true
	tbsgs := true

	scenario := 2
	if scenario == 0 { // original bootstrapping
		compactAKS = false
		aggregatedSecond = false
		tbsgs = false
	} else if scenario == 1 { // level-saving + lazy subsum
		compactAKS = true
		aggregatedSecond = true
		tbsgs = false
	} else if scenario == 2 { // level-saving + lazy subsum + TBSGS
		compactAKS = true
		aggregatedSecond = true
		tbsgs = true
	} else if scenario == 3 { // original boostrapping + TBSGS + adaptive subsum
		compactAKS = false
		aggregatedSecond = false
		tbsgs = true
	}

	for LogSlots := 14; LogSlots >= 9; LogSlots-- {
		for _, paramsLits := range DefaultParametersDense {
			ctsLogQ := 56
			if len(paramsLits.BootstrappingParams.CoeffsToSlotsFactorizationDepthAndLogScales) > 0 {
				ctsLogQ = paramsLits.BootstrappingParams.CoeffsToSlotsFactorizationDepthAndLogScales[0][0]
			}

			if compactAKS {
				paramsLits.SchemeParams.LogQ = append(paramsLits.SchemeParams.LogQ, ctsLogQ)

				if tbsgs {
					if LogSlots <= 13 { // stc starts to save levels
						paramsLits.SchemeParams.LogQ = append(paramsLits.SchemeParams.LogQ, ctsLogQ)
					}
				}

				if LogSlots == 13 || LogSlots <= 10 { // cts in four levels
					paramsLits.SchemeParams.LogQ = append(paramsLits.SchemeParams.LogQ, ctsLogQ)
				}
			}

			params, err := hefloat.NewParametersFromLiteral(paramsLits.SchemeParams)
			require.Nil(t, err)

			btpParamsLit := paramsLits.ToParametersLiteral()
			btpParamsLit.CompactAKS = compactAKS
			btpParamsLit.AggregatedSecondLevel = aggregatedSecond
			btpParamsLit.LogSlots = LogSlots
			btpParamsLit.TBSGS = tbsgs && LogSlots < 15

			if compactAKS {
				if tbsgs {
					if LogSlots <= 13 {
						btpParamsLit.S2C = btpParamsLit.S2C[:2] // stc in 2 levels
						if len(btpParamsLit.S2C[1]) > 1 {       // for param III
							btpParamsLit.S2C = btpParamsLit.S2C[1:]
						}
					}
					if LogSlots <= 10 {
						btpParamsLit.S2C = btpParamsLit.S2C[:1] // stc in 1 level
						if len(btpParamsLit.S2C[0]) > 1 {       // for param III
							btpParamsLit.S2C[0] = btpParamsLit.S2C[0][:1]
						}
					}
				} else {
					if LogSlots <= 10 {
						btpParamsLit.S2C = btpParamsLit.S2C[:2] // stc in 1 level
						if len(btpParamsLit.S2C[1]) > 1 {       // for param III
							btpParamsLit.S2C = btpParamsLit.S2C[1:]
						}
					}
				}

				if LogSlots >= 14 {
					btpParamsLit.C2S = append(btpParamsLit.C2S, btpParamsLit.C2S[len(btpParamsLit.C2S)-1])
				} else if LogSlots <= 10 {
					btpParamsLit.C2S = btpParamsLit.C2S[:3]
				}

				switch LogSlots {
				case 15:
					btpParamsLit.C2SMergeIndex = []int{5, 1, 3, 3, 3}
				case 14:
					btpParamsLit.C2SMergeIndex = []int{4, 1, 3, 3, 3}
				case 13:
					btpParamsLit.C2SMergeIndex = []int{5, 1, 4, 3}
				case 12:
					btpParamsLit.C2SMergeIndex = []int{4, 1, 4, 3}
				case 11:
					btpParamsLit.C2SMergeIndex = []int{4, 1, 3, 3}
				case 10:
					btpParamsLit.C2SMergeIndex = []int{3, 1, 3, 3}
				case 9:
					btpParamsLit.C2SMergeIndex = []int{3, 1, 3, 2}
				}
			} else {
				if LogSlots <= 10 {
					btpParamsLit.S2C = btpParamsLit.S2C[:2] // only keep the first two levels of the S2C
					if len(btpParamsLit.S2C[1]) > 1 {
						btpParamsLit.S2C = btpParamsLit.S2C[1:]
					}
				}

				if LogSlots <= 12 {
					btpParamsLit.C2S = btpParamsLit.C2S[:3]
				}
			}

			btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
			require.Nil(t, err)

			sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

			btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
			require.NoError(t, err)

			evaluator, err := NewEvaluator(btpParams, btpKeys)
			require.NoError(t, err)

			ecd := hefloat.NewEncoder(params)
			enc := rlwe.NewEncryptor(params, sk)
			dec := rlwe.NewDecryptor(params, sk)

			r := sampling.NewSource([32]byte{})
			values := make([]complex128, 1<<LogSlots)
			for i := range values {
				values[i] = r.Complex128(-1-1i, 1+1i)
			}

			plaintext := hefloat.NewPlaintext(params, 0)
			plaintext.LogDimensions = ring.Dimensions{Rows: 0, Cols: LogSlots}
			ecd.Encode(values, plaintext)

			ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
			require.NoError(t, enc.Encrypt(plaintext, ctQ0))

			ctQL, err := evaluator.Bootstrap(ctQ0)
			require.NoError(t, err)

			precStats := hefloat.GetPrecisionStats(params, ecd, dec, values, ctQL, 0, false)

			fmt.Println("LogSlots:", LogSlots, "Precision:", precStats.AvgPrec.Real, precStats.AvgPrec.Imag)
		}
	}
}

func TestGaloisElementsForCtS(t *testing.T) {
	paramsLit := hefloat.ParametersLiteral{
		LogN: 16,
		LogQ: []int{60, 40},
		LogP: []int{61},
	}
	params, err := hefloat.NewParametersFromLiteral(paramsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = params.LogN() - 1
	btpParamsLit.CompactAKS = true

	for logSlots := 14; logSlots >= 8; logSlots-- {
		switch logSlots {
		case 15:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 2, 4, 4}
		case 14:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 4, 4}
		case 13:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 4, 3}
		case 12:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 6}
		case 11:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 5}
		case 10:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 4}
		case 9:
			btpParamsLit.C2S = [][]int{{39}, {39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 1, 3}
		case 8:
			btpParamsLit.C2S = [][]int{{39}, {39}}
			btpParamsLit.C2SMergeIndex = []int{5, 3}
		}
		btpParamsLit.LogSlots = logSlots
		btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
		require.Nil(t, err)

		for i := range btpParams.C2S.Levels {

			// _, logN1, logN2, total := btpParams.C2S.BSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
			// fmt.Println("logN1:", logN1, "logN2:", logN2, len(logN1), len(logN2), "total:", len(total))
			_, logN1, logN2, logN3, total := btpParams.C2S.TSBSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
			fmt.Println("logN1:", logN1, "logN2:", logN2, "logN3:", logN3, len(logN1), len(logN2), len(logN3), "total:", len(total))
		}
		fmt.Println("logSlots:", logSlots, "len:", len(btpParams.GaloisElementsForCtS(params)), "Galois elements for CtS:", btpParams.GaloisElementsForCtS(params))
	}
}

func TestGaloisElementsForStC(t *testing.T) {
	paramsLit := hefloat.ParametersLiteral{
		LogN: 16,
		LogQ: []int{60, 40},
		LogP: []int{61},
	}
	params, err := hefloat.NewParametersFromLiteral(paramsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = params.LogN() - 1

	for logSlots := 14; logSlots >= 5; logSlots-- {
		if logSlots == 13 {
			btpParamsLit.S2C = [][]int{{39}, {39}}
		}
		if logSlots == 10 {
			btpParamsLit.S2C = [][]int{{39}}
		}
		if logSlots == 5 {
			btpParamsLit.S2C = [][]int{{39}}
		}
		if logSlots < 15 {
			btpParamsLit.TBSGS = true
		}

		btpParamsLit.LogSlots = logSlots
		btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
		require.Nil(t, err)

		fmt.Println("S2C:", btpParams.S2C.ComputeMergeIndex())
		for i := range btpParams.S2C.Levels {
			_, logN1, logN2, logN3, total := btpParams.S2C.TSBSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
			fmt.Println("s2bsgs index:", logN1, logN2, logN3, "len:", len(logN1), len(logN2), len(logN3), "total:", len(total))
			// _, logN1, logN2, total := btpParams.S2C.BSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
			// fmt.Println("s2bsgs index:", logN1, logN2, "len:", len(logN1), len(logN2), "total:", len(total))
		}
		fmt.Println("logSlots:", logSlots, "len:", len(btpParams.GaloisElementsForStC(params)), "Galois elements for StC:", btpParams.GaloisElementsForStC(params))
	}
}

// generateAllPartitions generates all integer partitions of n into k parts (each >= 1)
func generateAllPartitions(n, k int) [][]int {
	if k == 1 {
		return [][]int{{n}}
	}
	if n < k {
		return nil
	}

	var result [][]int
	for first := 1; first <= n-k+1; first++ {
		for _, rest := range generateAllPartitions(n-first, k-1) {
			partition := make([]int, k)
			partition[0] = first
			copy(partition[1:], rest)
			result = append(result, partition)
		}
	}
	return result
}

func TestBtpKeys(t *testing.T) {
	tbsgs := true

	type Result struct {
		ParamIndex    int
		LogSlots      int
		C2SMergeIndex []int
		S2CMergeIndex []int
		KeySizeMB     float64
		PrecisionReal float64
		PrecisionImag float64
	}

	var allResults []Result

	for LogSlots := 14; LogSlots >= 9; LogSlots-- {
		for paramIdx, paramsLits := range DefaultParametersDense {
			if paramIdx < 2 {
				continue
			}

			params, err := hefloat.NewParametersFromLiteral(paramsLits.SchemeParams)
			require.Nil(t, err)

			btpParamsLit := paramsLits.ToParametersLiteral()
			btpParamsLit.LogN = params.LogN()
			btpParamsLit.LogSlots = LogSlots
			btpParamsLit.TBSGS = tbsgs

			// Create temporary params to get actual depth (needed for merge index generation)
			tempBtpParams, err := NewParametersFromLiteral(params, btpParamsLit)
			if err != nil {
				t.Logf("Skipping param %d, logSlots %d: failed to create temp params: %v", paramIdx, LogSlots, err)
				continue
			}
			// Depth(false) returns the factorization depth (sum of Levels elements)
			// which is what we need to partition logSlots into merge indices
			c2sDepth := tempBtpParams.C2S.Depth(false)
			s2cDepth := tempBtpParams.S2C.Depth(false)

			// Generate all possible merge indices for C2S and S2C
			c2sPartitions := generateAllPartitions(LogSlots, c2sDepth)
			s2cPartitions := generateAllPartitions(LogSlots, s2cDepth)

			t.Logf("Testing param %d, LogSlots=%d: %d C2S partitions, %d S2C partitions", paramIdx, LogSlots, len(c2sPartitions), len(s2cPartitions))

			for _, c2sMergeIdx := range c2sPartitions {
				for _, s2cMergeIdx := range s2cPartitions {
					btpParamsLit.C2SMergeIndex = c2sMergeIdx
					btpParamsLit.S2CMergeIndex = s2cMergeIdx

					btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
					if err != nil {
						continue
					}

					sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

					btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
					if err != nil {
						continue
					}

					totalKeySizeMB := float64(btpKeys.BinarySize()) / 1000000.0

					// Test bootstrapping precision
					evaluator, err := NewEvaluator(btpParams, btpKeys)
					if err != nil {
						continue
					}

					ecd := hefloat.NewEncoder(params)
					enc := rlwe.NewEncryptor(params, sk)
					dec := rlwe.NewDecryptor(params, sk)

					r := sampling.NewSource([32]byte{})
					values := make([]complex128, 1<<LogSlots)
					for i := range values {
						values[i] = r.Complex128(-1-1i, 1+1i)
					}

					plaintext := hefloat.NewPlaintext(params, 0)
					plaintext.LogDimensions = ring.Dimensions{Rows: 0, Cols: LogSlots}
					ecd.Encode(values, plaintext)

					ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
					if err := enc.Encrypt(plaintext, ctQ0); err != nil {
						continue
					}

					ctQL, err := evaluator.Bootstrap(ctQ0)
					if err != nil {
						continue
					}

					precStats := hefloat.GetPrecisionStats(params, ecd, dec, values, ctQL, 0, false)

					result := Result{
						ParamIndex:    paramIdx,
						LogSlots:      LogSlots,
						C2SMergeIndex: c2sMergeIdx,
						S2CMergeIndex: s2cMergeIdx,
						KeySizeMB:     totalKeySizeMB,
						PrecisionReal: precStats.AvgPrec.Real,
						PrecisionImag: precStats.AvgPrec.Imag,
					}

					allResults = append(allResults, result)

					t.Logf("  C2S: %v, S2C: %v -> Keys: %.2f MB, Precision: %.2f+%.2fi bits",
						c2sMergeIdx, s2cMergeIdx, totalKeySizeMB, precStats.AvgPrec.Real, precStats.AvgPrec.Imag)
				}
			}
		}
	}

	// Find best results: least keys with best precision
	if len(allResults) > 0 {
		t.Logf("\n=== Summary: Best Results ===")

		// Group by param index and logSlots, find best for each
		type Key struct {
			ParamIdx int
			LogSlots int
		}
		bestByGroup := make(map[Key]Result)

		for _, r := range allResults {
			k := Key{r.ParamIndex, r.LogSlots}
			if existing, ok := bestByGroup[k]; !ok {
				bestByGroup[k] = r
			} else {
				// Prefer: smaller key size, and if similar, better precision
				if r.KeySizeMB < existing.KeySizeMB {
					bestByGroup[k] = r
				} else if r.KeySizeMB == existing.KeySizeMB {
					avgPrec := (r.PrecisionReal + r.PrecisionImag) / 2
					existingAvgPrec := (existing.PrecisionReal + existing.PrecisionImag) / 2
					if avgPrec > existingAvgPrec {
						bestByGroup[k] = r
					}
				}
			}
		}

		for k, r := range bestByGroup {
			t.Logf("Param %d, LogSlots %d: C2S=%v, S2C=%v, Keys=%.2f MB, Precision=%.2f+%.2fi bits",
				k.ParamIdx, k.LogSlots, r.C2SMergeIndex, r.S2CMergeIndex,
				r.KeySizeMB, r.PrecisionReal, r.PrecisionImag)
		}

		// Write all results to file
		outputFile := "btp_keys_results.txt"
		file, err := os.Create(outputFile)
		if err != nil {
			t.Fatalf("Failed to create output file: %v", err)
		}
		defer file.Close()

		// Write header
		fmt.Fprintf(file, "ParamIndex\tLogSlots\tC2SMergeIndex\tS2CMergeIndex\tKeySizeMB\tPrecisionReal\tPrecisionImag\n")

		// Helper function to format array as string
		formatArray := func(arr []int) string {
			if len(arr) == 0 {
				return "[]"
			}
			strs := make([]string, len(arr))
			for i, v := range arr {
				strs[i] = fmt.Sprintf("%d", v)
			}
			return "[" + strings.Join(strs, ",") + "]"
		}

		// Write all results
		for _, r := range allResults {
			c2sStr := formatArray(r.C2SMergeIndex)
			s2cStr := formatArray(r.S2CMergeIndex)
			fmt.Fprintf(file, "%d\t%d\t%s\t%s\t%.6f\t%.6f\t%.6f\n",
				r.ParamIndex, r.LogSlots, c2sStr, s2cStr,
				r.KeySizeMB, r.PrecisionReal, r.PrecisionImag)
		}

		t.Logf("\n=== All results written to %s ===", outputFile)
		t.Logf("Total results: %d", len(allResults))
	}
}

func TestDefaultParameters(t *testing.T) {
	original := true
	compactAKS := true && !original
	aggregatedSecond := true && !original
	adaptedMergeIndex := true && !original
	tbsgs := false
	LogSlots := 11
	if LogSlots == 15 {
		tbsgs = false
	}

	for i, paramsLits := range DefaultParametersDense {
		if i < 2 {
			// continue
		}

		if compactAKS {
			paramsLits.SchemeParams.LogQ = append(paramsLits.SchemeParams.LogQ, 60, 60)
		}

		params, err := hefloat.NewParametersFromLiteral(paramsLits.SchemeParams)
		require.Nil(t, err)

		btpParamsLit := paramsLits.ToParametersLiteral()
		btpParamsLit.CompactAKS = compactAKS
		btpParamsLit.AggregatedSecondLevel = aggregatedSecond
		btpParamsLit.LogSlots = LogSlots
		btpParamsLit.TBSGS = tbsgs
		// btpParamsLit.C2S = [][]int{{56}, {56}, {56}, {56}, {56}}
		// btpParamsLit.C2SMergeIndex = []int{5, 1, 2, 4, 3}
		// if LogSlots <= 13 {
		// btpParamsLit.S2C = btpParamsLit.S2C[:2] // only keep the first two levels of the S2C
		// 	if len(btpParamsLit.S2C[1]) > 1 {
		// btpParamsLit.S2C = btpParamsLit.S2C[1:2]
		// 	}
		// 	fmt.Println("S2C: ", btpParamsLit.S2C)
		// }

		fmt.Println(btpParamsLit.C2S)
		btpParamsLit.C2S = [][]int{{56}, {56}}
		btpParamsLit.S2C = [][]int{{39}, {39}}
		btpParamsLit.C2SMergeIndex = []int{5, 6}

		btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
		require.Nil(t, err)

		fmt.Println("S2C:", btpParams.S2C.ComputeMergeIndex())

		if adaptedMergeIndex {
			// computedMergeIndex := btpParams.C2S.ComputeMergeIndex()
			// btpParamsLit.C2SMergeIndex = computedMergeIndex[:]
			// diff := computedMergeIndex[1] - 2
			// btpParamsLit.C2SMergeIndex[0] += diff
			// btpParamsLit.C2SMergeIndex[1] = 2
			btpParamsLit.AggregatedSecondLevel = btpParams.C2S.AggregatedSecondLevel

			btpParams, err = NewParametersFromLiteral(params, btpParamsLit)
			require.Nil(t, err)
		}

		t.Logf("Scheme: LogN=%d/MaxLogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
		t.Logf("Bootstrapping: LogN=%d/MaxLogSlots=%d/LogSlots=%d/LogQP=%f/LogQ=%f/LogP=%f/LenQ:%d/LenP:%d",
			btpParams.BootstrappingParameters.LogN(),
			btpParams.BootstrappingParameters.LogMaxSlots(),
			LogSlots,
			btpParams.BootstrappingParameters.LogQP(),
			btpParams.BootstrappingParameters.LogQ(),
			btpParams.BootstrappingParameters.LogP(),
			btpParams.BootstrappingParameters.MaxLevelQ(),
			len(btpParams.BootstrappingParameters.P()))

		sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

		btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
		require.NoError(t, err)
		fmt.Println("galois keys:", len(btpKeys.GaloisKeys), "key size:", btpKeys.GaloisKeys.BinarySize()/1000/1000, "MB")
		fmt.Println("aggregated keys:", len(btpKeys.EvkAggregatedGaloisKeys), "key size:", btpKeys.EvkAggregatedGaloisKeys.BinarySize()/1000/1000, "MB")
		fmt.Println("GHS keys:", len(btpKeys.EvkCompactAKS), "key size:", btpKeys.EvkCompactAKS.BinarySize()/1000/1000, "MB")

		evaluator, err := NewEvaluator(btpParams, btpKeys)
		require.NoError(t, err)
		fmt.Println("CtS BSGS:")
		for i := range btpParams.C2S.Levels {
			if evaluator.C2SDFTMatrix.TBSGS && evaluator.C2SDFTMatrix.Matrices[i].BabyStep > 0 {
				_, logN1, logN2, logN3, _ := evaluator.C2SDFTMatrix.TSBSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
				fmt.Println("logN1:", logN1, "logN2:", logN2, "logN3:", logN3)
			} else {
				_, logN1, logN2, _ := evaluator.C2SDFTMatrix.BSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
				fmt.Println("logN1:", logN1, "logN2:", logN2)
			}

		}
		fmt.Println("StC BSGS:")
		for i := range btpParams.S2C.Levels {
			if evaluator.S2CDFTMatrix.TBSGS && evaluator.S2CDFTMatrix.Matrices[i].BabyStep > 0 {
				_, logN1, logN2, logN3, _ := evaluator.S2CDFTMatrix.TSBSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
				fmt.Println("logN1:", logN1, "logN2:", logN2, "logN3:", logN3)
			} else {
				_, logN1, logN2, _ := evaluator.S2CDFTMatrix.BSGSIndexAtLevel(btpParams.BootstrappingParameters, i)
				fmt.Println("logN1:", logN1, "logN2:", logN2)
			}

		}

		ecd := hefloat.NewEncoder(params)
		enc := rlwe.NewEncryptor(params, sk)
		dec := rlwe.NewDecryptor(params, sk)

		r := sampling.NewSource([32]byte{})

		values := make([]complex128, 1<<LogSlots)
		for i := range values {
			values[i] = r.Complex128(-1-1i, 1+1i)
		}

		plaintext := hefloat.NewPlaintext(params, 0)
		plaintext.LogDimensions = ring.Dimensions{Rows: 0, Cols: LogSlots}
		ecd.Encode(values, plaintext)

		ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
		require.NoError(t, enc.Encrypt(plaintext, ctQ0))
		fmt.Println("ctQ0 Cols:", ctQ0.LogDimensions.Cols)

		// Checks that the input ciphertext is at the level 0
		require.True(t, ctQ0.Level() == 0)

		// Bootstrapps the ciphertext
		ctQL, err := evaluator.Bootstrap(ctQ0)
		require.NoError(t, err)

		// Checks that the output ciphertext is at the max level of paramsN1
		require.True(t, ctQL.Level() == params.MaxLevel())
		require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

		verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)

		break
	}
}

func TestBootstrappingDefaultFullPacking(t *testing.T) {

	compactAKS := true
	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            12,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}
	// schemeParamsLit := hefloat.ParametersLiteral{
	// 	LogN:            16,
	// 	LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40},
	// 	LogP:            []int{61, 61, 61},
	// 	LogDefaultScale: 40,
	// }

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	if compactAKS {
		btpParamsLit = NewParametersLiteralCompactAKS()
	}
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = params.LogN() - 1
	btpParamsLit.AggregatedSecondLevel = false
	btpParamsLit.TBSGS = true

	// Insecure params for fast testing only
	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.NoError(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	ecd.Encode(values, plaintext)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))

	// Checks that the input ciphertext is at the level 0
	require.True(t, ctQ0.Level() == 0)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)
}

func TestBootstrappingDefaultSparsePacking(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            13,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	LogSlots := params.LogN() - 4

	compactAKS := true
	aggregatedSecondLevel := false
	btpParamsLit := NewParametersLiteral()
	if compactAKS {
		btpParamsLit = NewParametersLiteralCompactAKS()
	}
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = LogSlots
	btpParamsLit.EvalRound = false
	btpParamsLit.C2S = [][]int{{56}, {56}, {56}}
	btpParamsLit.S2C = [][]int{{39}}
	btpParamsLit.C2SMergeIndex = []int{5, 2, 2}
	btpParamsLit.CompactAKS = compactAKS
	btpParamsLit.AggregatedSecondLevel = aggregatedSecondLevel && compactAKS
	btpParamsLit.TBSGS = true

	// Insecure params for fast testing only
	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(t, err)
	fmt.Println("galois keys:", len(btpKeys.GaloisKeys), "key size:", btpKeys.GaloisKeys.BinarySize()/1000/1000, "MB")
	fmt.Println("aggregated keys:", len(btpKeys.EvkAggregatedGaloisKeys), "key size:", btpKeys.EvkAggregatedGaloisKeys.BinarySize()/1000/1000, "MB")
	fmt.Println("GHS keys:", len(btpKeys.EvkCompactAKS), "key size:", btpKeys.EvkCompactAKS.BinarySize()/1000/1000, "MB")

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.NoError(t, err)
	// fmt.Println("evaluator keys:", len(btpKeys.GaloisKeys))
	// fmt.Println("cts diagonals")
	// for _, mat := range evaluator.C2SDFTMatrix.Matrices {
	// 	if mat.BabyStep == 0 {
	// 		// fmt.Println("bsgs index")
	// 		fmt.Println(mat.BSGSIndex())
	// 	} else {
	// 		// fmt.Println("tsbsgs index")
	// 		fmt.Println(mat.TSBSGSIndex())
	// 	}
	// }

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, 1<<LogSlots)
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	plaintext.LogDimensions = ring.Dimensions{Rows: 0, Cols: LogSlots}
	ecd.Encode(values, plaintext)
	// fmt.Println("plaintext.LogDimensions", plaintext.LogDimensions)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))
	// fmt.Println("encrypted")
	// Checks that the input ciphertext is at the level 0
	require.True(t, ctQ0.Level() == 0)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)
}

func TestBootstrappingWithoutEvalRound(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            10,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	schemeParamsLit.LogNthRoot = schemeParamsLit.LogN + 1
	schemeParamsLit.LogN -= 3

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN() + 3
	btpParamsLit.LogSlots = params.LogN() - 1
	btpParamsLit.EvalRound = false
	btpParamsLit.C2S = [][]int{{56}, {56}, {56}, {56}}
	btpParamsLit.S2C = [][]int{{39}, {39}, {39}}
	// btpParamsLit.AggregatedSecondLevel = true
	// btpParamsLit.CompactAKS = true

	// Insecure params for fast testing only
	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	// sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()
	sk := rlwe.NewKeyGenerator(params).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.NoError(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	t.Log("params.MaxSlots()", params.MaxSlots(), "btpParamsLit.LogSlots", btpParamsLit.LogSlots, "schemeParamsLit.LogN", schemeParamsLit.LogN)
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	ecd.Encode(values, plaintext)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))

	// Checks that the input ciphertext is at the level 0
	require.True(t, ctQ0.Level() == 0)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)
}

func TestBootstrappingWithoutKeyEncapsulation(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            13,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = params.LogN() - 1
	btpParamsLit.EphemeralSecretWeight = 0
	btpParamsLit.Mod1Interval = 25
	btpParamsLit.Mod1Degree = 63

	// Insecure params for fast testing only
	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.NoError(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	ecd.Encode(values, plaintext)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))

	// Checks that the input ciphertext is at the level 0
	require.True(t, ctQ0.Level() == 0)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)
}

func TestBootstrappingWithIterations(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            10,
		LogQ:            []int{60, 40, 40, 40},
		LogP:            []int{61},
		LogDefaultScale: 80,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN()
	btpParamsLit.LogSlots = params.LogN() - 1

	// Insecure params for fast testing only
	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParamsLit.Iterations.BootstrappingPrecision = []float64{25, 25}
	btpParamsLit.Iterations.ReservedPrimeBitSize = 28

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.NoError(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 1)
	ecd.Encode(values, plaintext)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))

	// Checks that the input ciphertext is at the level 1
	require.True(t, ctQ0.Level() == 1)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)
}

func TestBootstrappingWithRingDegreeSwitch(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            10,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	schemeParamsLit.LogNthRoot = schemeParamsLit.LogN + 1
	schemeParamsLit.LogN--

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN() + 1
	btpParamsLit.LogSlots = params.LogN()

	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(params).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.Nil(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.Nil(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	ecd.Encode(values, plaintext)

	ctQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctQ0))

	// Checks that the input ciphertext is at the level 0
	require.True(t, ctQ0.Level() == 0)

	// Bootstrapps the ciphertext
	ctQL, err := evaluator.Bootstrap(ctQ0)

	if err != nil {
		t.Fatal(err)
	}

	// Checks that the output ciphertext is at the max level of params
	require.True(t, ctQL.Level() == params.MaxLevel())
	require.True(t, ctQL.Scale.Equal(params.DefaultScale()))

	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctQL, t)

}

func TestBootstrappingPackedWithRingDegreeSwitch(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            10,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	schemeParamsLit.LogNthRoot = schemeParamsLit.LogN + 1
	schemeParamsLit.LogN -= 3

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN() + 3
	btpParamsLit.LogSlots = params.LogN() + 2

	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(params).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.Nil(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.Nil(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]complex128, params.MaxSlots())
	for i := range values {
		values[i] = r.Complex128(-1-1i, 1+1i)
	}

	pt := hefloat.NewPlaintext(params, 0)

	cts := make([]rlwe.Ciphertext, 7)
	for i := range cts {
		require.NoError(t, ecd.Encode(utils.RotateSlice(values, i), pt))
		ct := hefloat.NewCiphertext(params, 1, pt.Level())
		require.NoError(t, enc.Encrypt(pt, ct))
		cts[i] = *ct
	}

	if cts, err = evaluator.BootstrapMany(cts); err != nil {
		t.Fatal(err)
	}

	for i := range cts {
		// Checks that the output ciphertext is at the max level of paramsN1
		require.True(t, cts[i].Level() == params.MaxLevel())
		require.True(t, cts[i].Scale.Equal(params.DefaultScale()))
		require.True(t, cts[i].LogSlots() == params.LogMaxSlots())
		verifyTestVectorsBootstrapping(params, ecd, dec, utils.RotateSlice(values, i), &cts[i], t)
	}
}

func TestBootstrappingWithRingTypeSwitch(t *testing.T) {

	schemeParamsLit := hefloat.ParametersLiteral{
		LogN:            10,
		LogQ:            []int{60, 40},
		LogP:            []int{61},
		LogDefaultScale: 40,
		RingType:        ring.ConjugateInvariant,
	}

	if *flagLongTest {
		schemeParamsLit.LogN = 16
	}

	schemeParamsLit.LogNthRoot = schemeParamsLit.LogN + 1
	schemeParamsLit.LogN--

	params, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
	require.Nil(t, err)

	btpParamsLit := NewParametersLiteral()
	btpParamsLit.LogN = params.LogN() + 1
	btpParamsLit.LogSlots = params.LogN()

	if !*flagLongTest {
		// Corrects the message ratio to take into account the smaller number of slots and keep the same precision
		btpParamsLit.LogMessageRatio += 16 - params.LogN()
	}

	btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
	require.Nil(t, err)

	t.Logf("Scheme: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.ResidualParameters.LogN(), btpParams.ResidualParameters.LogMaxSlots(), btpParams.ResidualParameters.LogQP())
	t.Logf("Bootstrapping: LogN=%d/LogSlots=%d/LogQP=%f", btpParams.BootstrappingParameters.LogN(), btpParams.BootstrappingParameters.LogMaxSlots(), btpParams.BootstrappingParameters.LogQP())

	sk := rlwe.NewKeyGenerator(params).GenSecretKeyNew()

	btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
	require.Nil(t, err)

	evaluator, err := NewEvaluator(btpParams, btpKeys)
	require.Nil(t, err)

	ecd := hefloat.NewEncoder(params)
	enc := rlwe.NewEncryptor(params, sk)
	dec := rlwe.NewDecryptor(params, sk)

	r := sampling.NewSource([32]byte{})

	values := make([]float64, params.MaxSlots())
	for i := range values {
		values[i] = r.Float64(-1, 1)
	}

	plaintext := hefloat.NewPlaintext(params, 0)
	require.NoError(t, ecd.Encode(values, plaintext))

	ctLeftQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctLeftQ0))

	ctRightQ0 := hefloat.NewCiphertext(params, 1, plaintext.Level())
	require.NoError(t, enc.Encrypt(plaintext, ctRightQ0))

	// Checks that the input ciphertext is at the level 0
	require.True(t, ctLeftQ0.Level() == 0)
	require.True(t, ctRightQ0.Level() == 0)

	// Bootstraps the ciphertext
	ctLeftQL, ctRightQL, err := evaluator.EvaluateConjugateInvariant(ctLeftQ0, ctRightQ0)
	require.NoError(t, err)

	// Checks that the output ciphertext is at the max level of paramsN1
	require.True(t, ctLeftQL.Level() == params.MaxLevel())
	require.True(t, ctLeftQL.Scale.Equal(params.DefaultScale()))
	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctLeftQL, t)

	require.True(t, ctRightQL.Level() == params.MaxLevel())
	require.True(t, ctRightQL.Scale.Equal(params.DefaultScale()))
	verifyTestVectorsBootstrapping(params, ecd, dec, values, ctRightQL, t)
}

func verifyTestVectorsBootstrapping(params hefloat.Parameters, encoder *hefloat.Encoder, decryptor *rlwe.Decryptor, valuesWant, element interface{}, t *testing.T) {

	precStats := hefloat.GetPrecisionStats(params, encoder, decryptor, valuesWant, element, 0, false)
	if *printPrecisionStats {
		t.Log(precStats.String())
	}

	minPrec := math.Log2(params.DefaultScale().Float64()) - float64(params.LogN()+2)
	if minPrec < 0 {
		minPrec = 0
	}

	minPrec -= 10

	require.GreaterOrEqual(t, precStats.AvgPrec.Real, minPrec)
	require.GreaterOrEqual(t, precStats.AvgPrec.Imag, minPrec)
}
