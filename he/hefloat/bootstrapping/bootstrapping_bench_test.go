package bootstrapping

import (
	"fmt"
	"os"
	"strconv"
	"testing"
	"time"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/stretchr/testify/require"
)

func ParamsToString(params hefloat.Parameters, LogSlots int, opname string) string {
	return fmt.Sprintf("%slogN=%d/LogSlots=%d/logQP=%f/levels=%d/a=%d/b=%d",
		opname,
		params.LogN(),
		LogSlots,
		params.LogQP(),
		params.MaxLevel()+1,
		params.PCount(),
		len(params.DecompositionMatrixDimensions(params.MaxLevelQ(), params.MaxLevelP(), rlwe.DigitDecomposition{})))
}

func benchEnvInt(b *testing.B, name string) (int, bool) {
	s, ok := os.LookupEnv(name)
	if !ok {
		return 0, false
	}
	v, err := strconv.Atoi(s)
	if err != nil {
		b.Fatalf("%s=%q: %v", name, s, err)
	}
	return v, true
}

func BenchmarkComponents(b *testing.B) {
	compactAKS := false
	aggregatedSecond := false
	aggregatedFirst := false
	tbsgs := false

	scenario := 0
	if v, ok := os.LookupEnv("BENCH_SCENARIO"); ok {
		n, err := strconv.Atoi(v)
		if err != nil {
			b.Fatalf("BENCH_SCENARIO=%q: %v", v, err)
		}
		scenario = n
	}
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
	} else if scenario == 4 { // LCR+AKS on the first layer (aggregated hybrid, full P)
		aggregatedFirst = true
	} else if scenario == 3 { // original boostrapping + TBSGS + adaptive subsum
		compactAKS = false
		aggregatedSecond = false
		tbsgs = true
	}

	for LogSlots := 15; LogSlots >= 9; LogSlots-- {
		if want, ok := benchEnvInt(b, "BENCH_LOGSLOTS"); ok && want != LogSlots {
			continue
		}
		count := 10

		lits := DefaultParametersDense
		if aggregatedFirst {
			// The LCR arrangement consumes one level less, so it runs on the +1-prime chain;
			// a second spare prime keeps the rest of the circuit (scale bookkeeping / EvalMod)
			// inside the chain, so that a full Total can be measured.
			lits = DefaultParametersDenseLCR
		}

		for i, paramsLits := range lits {
			if want, ok := benchEnvInt(b, "BENCH_PARAMSET"); ok && want != i {
				continue
			}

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
			require.Nil(b, err)

			btpParamsLit := paramsLits.ToParametersLiteral()
			btpParamsLit.CompactAKS = compactAKS
			btpParamsLit.AggregatedSecondLevel = aggregatedSecond
			btpParamsLit.AggregatedFirstLayer = aggregatedFirst
			fmt.Printf("[bench] scenario=%d compactAKS=%v aggSecond=%v aggFirst=%v tbsgs=%v LogSlots=%d\n", scenario, compactAKS, aggregatedSecond, aggregatedFirst, tbsgs, LogSlots)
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
			fmt.Printf("[bench2] lit.AggFirst=%v params.C2S.AggFirst=%v\n", btpParamsLit.AggregatedFirstLayer, btpParams.C2S.AggregatedFirstLayer)
			require.Nil(b, err)

			sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

			btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
			require.NoError(b, err)
			fmt.Println("galois keys:", len(btpKeys.GaloisKeys), "key size:", btpKeys.GaloisKeys.BinarySize()/1000/1000, "MB")
			fmt.Println("aggregated keys:", len(btpKeys.EvkAggregatedGaloisKeys), "key size:", btpKeys.EvkAggregatedGaloisKeys.BinarySize()/1000/1000, "MB")
			fmt.Println("GHS keys:", len(btpKeys.EvkCompactAKS), "key size:", btpKeys.EvkCompactAKS.BinarySize()/1000/1000, "MB")

			eval, err := NewEvaluator(btpParams, btpKeys)
			require.NoError(b, err)

			fmt.Println("CtS Plaintext Size:")
			for i, mat := range eval.C2SDFTMatrix.Matrices {
				// the rule for statistics about PtSize:
				// scenario 0: sum of `vecSize`
				// scenario 1: sum of `vecSize` except the first and second CtS ptSize (as they are aggregated)
				// scenario 2: sum of `packedVecSize`, if `packedVecSize` is zero then add the corresponded `vecSize`
				//    also except the first and second CtS ptSize (as they are aggregated)
				// scenario 3: sum of `packedVecSize`, if `packedVecSize` is zero then add the corresponded `vecSize`
				//    now count the first and second StC ptSize, there's no aggregation anymore
				vecSize, packedVecSize := 0, 0
				for _, vec := range mat.Vec {
					vecSize += len(vec.Q)
				}
				for _, vec := range mat.PackedVec {
					packedVecSize += len(vec.Q)
				}
				fmt.Printf("Level %d: vecSize=%d, packedVecSize=%d\n", i, vecSize, packedVecSize)
			}

			fmt.Println("StC Plaintext Size:")
			for i, mat := range eval.S2CDFTMatrix.Matrices {
				vecSize, packedVecSize := 0, 0
				for _, vec := range mat.Vec {
					vecSize += len(vec.Q)
				}
				for _, vec := range mat.PackedVec {
					packedVecSize += len(vec.Q)
				}
				fmt.Printf("Level %d: vecSize=%d, packedVecSize=%d\n", i, vecSize, packedVecSize)
			}

			// b.N = 10
			b.Run(ParamsToString(params, btpParams.LogMaxDimensions().Cols, fmt.Sprintf("Bootstrap/%d/compactAKS=%t/aggregatedSecond=%t", i, compactAKS, aggregatedSecond)), func(b *testing.B) {
				var err error

				var ScaleDownTime, ModUpTime, CtSTime, EvalModTime, StCTime []time.Duration
				ct := hefloat.NewCiphertext(params, 1, 0)
				ct.LogDimensions.Cols = LogSlots
				var t time.Time
				var ct0, ct1 *rlwe.Ciphertext

				for i := 0; i < count; i++ {

					// ScaleDown
					t = time.Now()
					_, _, err = eval.ScaleDown(ct)
					require.NoError(b, err)

					ScaleDownTime = append(ScaleDownTime, time.Since(t))
				}
				ct, _, err = eval.ScaleDown(ct)
				require.NoError(b, err)
				b.Log("ScaleDown:", ScaleDownTime, ct.Level(), ct.Scale.Float64())

				rQ := eval.BootstrappingParameters.RingQ()
				ct.ResizeQ(rQ.Level())
				for i := 0; i < count; i++ {
					// ModUp ct_{Q_0} -> ct_{Q_L}
					t = time.Now()
					_, err = eval.ModUpResized(ct)
					require.NoError(b, err)

					ModUpTime = append(ModUpTime, time.Since(t))
				}
				ct, err = eval.ModUpResized(ct)
				require.NoError(b, err)
				b.Log("ModUp    :", ModUpTime, ct.Level(), ct.Scale.Float64())

				for i := 0; i < count; i++ {
					// Part 1 : Coeffs to slots
					ct0 := hefloat.NewCiphertext(params, 1, ct.Level())
					ct1 := hefloat.NewCiphertext(params, 1, ct.Level())
					t = time.Now()
					// ct0, ct1, err = eval.CoeffsToSlots(ct)
					eval.CoeffsToSlotsNoNew(ct, ct0, ct1)
					require.NoError(b, err)
					CtSTime = append(CtSTime, time.Since(t))
				}
				ct0, ct1, err = eval.CoeffsToSlots(ct)
				require.NoError(b, err)
				b.Log("CtS      :", CtSTime, ct0.Level(), ct0.Scale.Float64())

				for i := 0; i < count; i++ {
					// Part 2 : SineEval
					t = time.Now()
					_, err = eval.EvalMod(ct0)
					require.NoError(b, err)
					if ct1 != nil {
						_, err = eval.EvalMod(ct1)
						require.NoError(b, err)
					}
					EvalModTime = append(EvalModTime, time.Since(t))
				}
				ct0, err = eval.EvalMod(ct0)
				require.NoError(b, err)
				if ct1 != nil {
					ct1, err = eval.EvalMod(ct1)
					require.NoError(b, err)
				}
				b.Log("EvalMod  :", EvalModTime, ct0.Level(), ct0.Scale.Float64())

				for i := 0; i < count; i++ {
					// Part 3 : Slots to coeffs
					ctOut := ct0.Clone()
					t = time.Now()
					// _, err = eval.SlotsToCoeffs(ct0, ct1)
					eval.SlotsToCoeffsNoNew(ct0, ct1, ctOut)
					require.NoError(b, err)
					StCTime = append(StCTime, time.Since(t))
				}
				ct0, err = eval.SlotsToCoeffs(ct0, ct1)
				require.NoError(b, err)
				b.Log("StC      :", StCTime, ct0.Level(), ct0.Scale.Float64())
			})
		}
	}
}

func BenchmarkBootstrapAllDefaults(b *testing.B) {
	original := false
	compactAKS := true && !original
	aggregatedSecond := true && !original
	adaptedMergeIndex := true && !original
	tbsgs := true && !original
	LogSlots := 15
	if LogSlots == 15 {
		tbsgs = false
	}

	for i, paramsLits := range DefaultParametersDense {

		params, err := hefloat.NewParametersFromLiteral(paramsLits.SchemeParams)
		require.Nil(b, err)

		btpParamsLit := paramsLits.ToParametersLiteral()
		btpParamsLit.CompactAKS = compactAKS
		btpParamsLit.AggregatedSecondLevel = aggregatedSecond
		btpParamsLit.LogSlots = LogSlots
		btpParamsLit.TBSGS = tbsgs
		if compactAKS {
			btpParamsLit.C2S = append(btpParamsLit.C2S, btpParamsLit.C2S[len(btpParamsLit.C2S)-1])
			btpParamsLit.C2SMergeIndex = []int{6, 1, 2, 4, 2}
		}
		if LogSlots <= 13 {
			btpParamsLit.S2C = btpParamsLit.S2C[:2] // only keep the first two levels of the S2C
			if len(btpParamsLit.S2C[1]) > 1 {
				btpParamsLit.S2C = btpParamsLit.S2C[:1]
			}
		}

		btpParams, err := NewParametersFromLiteral(params, btpParamsLit)
		require.Nil(b, err)

		if adaptedMergeIndex {
			// computedMergeIndex := btpParams.C2S.ComputeMergeIndex()
			// btpParamsLit.C2SMergeIndex = computedMergeIndex[:]
			// diff := computedMergeIndex[1] - 2
			// btpParamsLit.C2SMergeIndex[0] += diff
			// btpParamsLit.C2SMergeIndex[1] = 2
			btpParamsLit.AggregatedSecondLevel = btpParams.C2S.AggregatedSecondLevel

			btpParams, err = NewParametersFromLiteral(params, btpParamsLit)
			require.Nil(b, err)
		}

		sk := rlwe.NewKeyGenerator(btpParams.BootstrappingParameters).GenSecretKeyNew()

		btpKeys, _, err := btpParams.GenEvaluationKeys(sk)
		require.NoError(b, err)
		fmt.Println("galois keys:", len(btpKeys.GaloisKeys), "key size:", btpKeys.GaloisKeys.BinarySize()/1000/1000, "MB")
		fmt.Println("aggregated keys:", len(btpKeys.EvkAggregatedGaloisKeys), "key size:", btpKeys.EvkAggregatedGaloisKeys.BinarySize()/1000/1000, "MB")
		fmt.Println("GHS keys:", len(btpKeys.EvkCompactAKS), "key size:", btpKeys.EvkCompactAKS.BinarySize()/1000/1000, "MB")

		eval, err := NewEvaluator(btpParams, btpKeys)
		require.NoError(b, err)

		b.Run(ParamsToString(params, btpParams.LogMaxDimensions().Cols, fmt.Sprintf("Bootstrap/%d/compactAKS=%t/aggregatedSecond=%t", i, compactAKS, aggregatedSecond)), func(b *testing.B) {
			var err error
			for i := 0; i < b.N; i++ {

				b.StopTimer()
				ct := hefloat.NewCiphertext(params, 1, 0)
				ct.LogDimensions.Cols = LogSlots
				b.StartTimer()

				var t time.Time
				var ct0, ct1 *rlwe.Ciphertext

				// ScaleDown
				t = time.Now()
				ct, _, err = eval.ScaleDown(ct)
				require.NoError(b, err)
				b.Log("ScaleDown:", time.Since(t), ct.Level(), ct.Scale.Float64())

				// ModUp ct_{Q_0} -> ct_{Q_L}
				t = time.Now()
				ct, err = eval.ModUp(ct)
				require.NoError(b, err)
				b.Log("ModUp    :", time.Since(t), ct.Level(), ct.Scale.Float64())

				// Part 1 : Coeffs to slots
				t = time.Now()
				ct0, ct1, err = eval.CoeffsToSlots(ct)
				require.NoError(b, err)
				b.Log("CtS      :", time.Since(t), ct0.Level(), ct0.Scale.Float64())

				if eval.EvalRound {
					t = time.Now()
					_, _, err = eval.CoeffsToSlotsBypass(ct)
					require.NoError(b, err)
					b.Log("CtS Bypass:", time.Since(t), ct0.Level(), ct0.Scale.Float64())
				}

				// Part 2 : SineEval
				t = time.Now()
				ct0, err = eval.EvalMod(ct0)
				require.NoError(b, err)
				if ct1 != nil {
					ct1, err = eval.EvalMod(ct1)
					require.NoError(b, err)
				}
				b.Log("EvalMod  :", time.Since(t), ct0.Level(), ct0.Scale.Float64())

				// Part 3 : Slots to coeffs
				t = time.Now()
				ct0, err = eval.SlotsToCoeffs(ct0, ct1)
				require.NoError(b, err)
				b.Log("StC      :", time.Since(t), ct0.Level(), ct0.Scale.Float64())
			}
		})
	}
}

func BenchmarkOriginalBootstrap(b *testing.B) {

	paramsLit := hefloat.ParametersLiteral{
		LogN:            16,
		LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40},
		LogP:            []int{61, 61, 61},
		LogDefaultScale: 40,
	}

	btpLit := NewParametersLiteralCompactAKS()
	// btpLit := NewParametersLiteral()

	params, err := hefloat.NewParametersFromLiteral(paramsLit)
	require.NoError(b, err)

	btpParams, err := NewParametersFromLiteral(params, btpLit)
	require.Nil(b, err)

	kgen := rlwe.NewKeyGenerator(params)
	sk := kgen.GenSecretKeyNew()

	evk, _, err := btpParams.GenEvaluationKeys(sk)
	require.NoError(b, err)

	eval, err := NewEvaluator(btpParams, evk)
	require.NoError(b, err)

	b.Run(ParamsToString(params, btpParams.LogMaxDimensions().Cols, "Bootstrap/"), func(b *testing.B) {

		var err error

		for i := 0; i < b.N; i++ {

			b.StopTimer()
			ct := hefloat.NewCiphertext(params, 1, 0)
			b.StartTimer()

			var t time.Time
			var ct0, ct1 *rlwe.Ciphertext

			// ScaleDown
			t = time.Now()
			ct, _, err = eval.ScaleDown(ct)
			require.NoError(b, err)
			b.Log("ScaleDown:", time.Since(t), ct.Level(), ct.Scale.Float64())

			// ModUp ct_{Q_0} -> ct_{Q_L}
			t = time.Now()
			ct, err = eval.ModUp(ct)
			require.NoError(b, err)
			b.Log("ModUp    :", time.Since(t), ct.Level(), ct.Scale.Float64())

			// Part 1 : Coeffs to slots
			t = time.Now()
			ct0, ct1, err = eval.CoeffsToSlots(ct)
			require.NoError(b, err)
			b.Log("CtS      :", time.Since(t), ct0.Level(), ct0.Scale.Float64())

			if eval.EvalRound {
				t = time.Now()
				_, _, err = eval.CoeffsToSlotsBypass(ct)
				require.NoError(b, err)
				b.Log("CtS Bypass:", time.Since(t), ct0.Level(), ct0.Scale.Float64())
			}

			// Part 2 : SineEval
			t = time.Now()
			ct0, err = eval.EvalMod(ct0)
			require.NoError(b, err)
			if ct1 != nil {
				ct1, err = eval.EvalMod(ct1)
				require.NoError(b, err)
			}
			b.Log("EvalMod  :", time.Since(t), ct0.Level(), ct0.Scale.Float64())

			// Part 3 : Slots to coeffs
			t = time.Now()
			ct0, err = eval.SlotsToCoeffs(ct0, ct1)
			require.NoError(b, err)
			b.Log("StC      :", time.Since(t), ct0.Level(), ct0.Scale.Float64())
		}
	})
}
