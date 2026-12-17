package bootstrapping

import (
	"fmt"
	"math"
	"math/rand"
	"testing"
	"time"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/stretchr/testify/require"
)

// HELR benchmark configuration
const (
	helrFeatures  = 8
	helrEpochs    = 10
	helrLR        = 0.5
	helrSigmoidA0 = 0.5
	helrSigmoidA1 = 1.20096 / 8.0
	helrSigmoidA3 = -0.81562 / 512.0
)

// newHELRParametersLiteral constructs scheme and bootstrapping parameters
// for a given inputLength, adapted from the current repo's NewParametersLiteralForSorting.
func newHELRParametersLiteral(inputLength int) (schemeParamsLit hefloat.ParametersLiteral, p ParametersLiteral) {
	logQ0 := 56
	logQi := 51
	logP0 := 60
	logQStC := 39
	logQCtS := 56
	residualQLevel := 10

	schemeParamsLit.LogN = 16
	schemeParamsLit.LogDefaultScale = 40

	schemeParamsLit.LogQ = []int{logQ0}
	for i := 0; i < residualQLevel; i++ {
		schemeParamsLit.LogQ = append(schemeParamsLit.LogQ, logQi)
	}
	schemeParamsLit.LogP = []int{logP0, logP0, logP0, logP0, logP0, logP0}
	if inputLength > 1024 {
		schemeParamsLit.LogP = append(schemeParamsLit.LogP, logP0)
	}

	logSlots := int(math.Ceil(math.Log2(float64(inputLength))))
	p.LogN = 16
	p.LogSlots = logSlots
	p.LogMessageRatio = 8
	p.LogP = schemeParamsLit.LogP
	p.Xs = &ring.Ternary{H: 192}
	p.Xe = &rlwe.DefaultXe
	p.EvalRound = false
	p.C2S = [][]int{{logQCtS}}
	p.S2C = [][]int{{logQStC}}
	if inputLength > 32 && inputLength <= 1024 {
		p.C2S = append(p.C2S, []int{logQCtS})
		p.S2C = append(p.S2C, []int{logQStC})
	}
	if inputLength > 1024 {
		p.C2S = append(p.C2S, []int{logQCtS})
		p.S2C = append(p.S2C, []int{logQStC})
	}

	p.Mod1Type = hefloat.CosDiscrete
	p.Mod1Degree = 30
	p.Mod1Interval = 16
	p.Mod1LogScale = logQ0
	p.DoubleAngle = 3
	p.Mod1InvDegree = 0
	p.EphemeralSecretWeight = 32
	p.Iterations = Iterations{}
	p.Initialized = true
	return
}

// BenchmarkHELR benchmarks HELR training under two bootstrapping configurations:
//  1. Standard bootstrap
//  2. CompactAKS + AggregatedSecondLevel + TBSGS + C2SMergeIndex
//
// It sweeps inputLength from 256 to 16384 (samples = inputLength / features).
//
// Run with:
//
//	go test -bench BenchmarkHELR -run ^$ -timeout 0 -count 1 ./he/hefloat/bootstrapping/ -v 2>&1 | tee helr_bench.log
func BenchmarkHELR(b *testing.B) {
	count := 2

	for _, inputLength := range []int{256, 16384} {
		samples := inputLength / helrFeatures

		var dur0, dur1 []time.Duration

		features, labels, _ := helrGenerateDataset(samples, helrFeatures)

		for origin := 0; origin < 2; origin++ {
			isCompactAKS := origin == 1
			fmt.Printf("\n===== inputLength=%d (samples=%d) | Standard=%v =====\n", inputLength, samples, origin == 0)

			schemeParamsLit, btpParamsLit := newHELRParametersLiteral(inputLength)
			schemeParams, err := hefloat.NewParametersFromLiteral(schemeParamsLit)
			require.NoError(b, err)

			if isCompactAKS {
				btpParamsLit.CompactAKS = true
				btpParamsLit.AggregatedSecondLevel = true
				btpParamsLit.TBSGS = true

				switch inputLength {
				case 256:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{4, 1, 3}
				case 512:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{5, 1, 3}
				case 1024:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{5, 1, 4}
				case 2048:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{4, 1, 3, 3}
				case 4096:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{4, 1, 4, 3}
				case 8192:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{5, 1, 4, 3}
				case 16384:
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2S = append(btpParamsLit.C2S, []int{56})
					btpParamsLit.C2SMergeIndex = []int{4, 1, 3, 3, 3}
				}
			}

			btpParams, err := NewParametersFromLiteral(schemeParams, btpParamsLit)
			require.NoError(b, err)

			btpSchemeParams := btpParams.BootstrappingParameters
			b.Logf("inputLength=%d, CompactAKS=%v, LogQP=%.1f, LogQ=%.1f, LogSlots=%d, MaxLevel=%d",
				inputLength, isCompactAKS, btpSchemeParams.LogQP(), btpSchemeParams.LogQ(),
				btpParams.LogMaxDimensions().Cols, schemeParams.MaxLevel())

			kgen := rlwe.NewKeyGenerator(btpSchemeParams)
			sk := kgen.GenSecretKeyNew()

			btpKeys, skBtp, err := btpParams.GenEvaluationKeys(sk)
			require.NoError(b, err)

			extraRotations := []int{}
			for k := 1; k < helrFeatures; k *= 2 {
				extraRotations = append(extraRotations, k)
			}
			for k := helrFeatures; k < inputLength; k *= 2 {
				extraRotations = append(extraRotations, k)
				extraRotations = append(extraRotations, -k)
			}
			galoisElements := make([]uint64, len(extraRotations))
			for i, rot := range extraRotations {
				galoisElements[i] = btpSchemeParams.GaloisElement(rot)
			}
			extraGKs := kgen.GenGaloisKeysNew(galoisElements, skBtp)
			for _, gk := range extraGKs {
				btpKeys.MemEvaluationKeySet.GaloisKeys[gk.GaloisElement] = gk
			}

			encoder := hefloat.NewEncoder(schemeParams)
			encryptor := rlwe.NewEncryptor(schemeParams, sk)
			decryptor := rlwe.NewDecryptor(schemeParams, sk)

			btpEval, err := NewEvaluator(btpParams, btpKeys)
			require.NoError(b, err)

			logSlots := int(math.Ceil(math.Log2(float64(inputLength))))

			xPacked := make([]float64, inputLength)
			for i := 0; i < samples; i++ {
				for j := 0; j < helrFeatures; j++ {
					xPacked[i*helrFeatures+j] = features[i][j]
				}
			}
			ctXInit := helrEncrypt(encoder, encryptor, schemeParams, xPacked, logSlots)

			yPacked := make([]float64, inputLength)
			for i := 0; i < samples; i++ {
				yPacked[i*helrFeatures] = labels[i]
			}
			ctYInit := helrEncrypt(encoder, encryptor, schemeParams, yPacked, logSlots)

			wPacked := make([]float64, inputLength)
			ctWInit := helrEncrypt(encoder, encryptor, schemeParams, wPacked, logSlots)

			featureMask := make([]float64, inputLength)
			for i := 0; i < samples; i++ {
				featureMask[i*helrFeatures] = 1.0
			}

			for ii := 0; ii < count; ii++ {
				fmt.Printf("  Run %d/%d (CompactAKS=%v)\n", ii+1, count, isCompactAKS)

				ctX := ctXInit.Clone()
				ctY := ctYInit.Clone()
				ctW := ctWInit.Clone()

				var totalBootstrapDur time.Duration
				bootstrapCount := 0
				trainingStart := time.Now()

				for epoch := 0; epoch < helrEpochs; epoch++ {
					epochStart := time.Now()

					// 1. z = X * W, then rotate-and-sum over feature dim
					ctXc, ctWc := ctX, ctW
					xLvl, wLvl := ctXc.Level(), ctWc.Level()
					tgt := helrMinInt(xLvl, wLvl)
					if xLvl > tgt {
						ctXc = ctXc.Clone()
						btpEval.DropLevel(ctXc, xLvl-tgt)
					}
					if wLvl > tgt {
						ctWc = ctWc.Clone()
						btpEval.DropLevel(ctWc, wLvl-tgt)
					}

					ctZ, err := btpEval.MulRelinNew(ctXc, ctWc)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctZ, ctZ))

					for k := 1; k < helrFeatures; k *= 2 {
						ctRot, err := btpEval.RotateNew(ctZ, k)
						require.NoError(b, err)
						require.NoError(b, btpEval.Add(ctZ, ctRot, ctZ))
					}

					ctZ, err = btpEval.MulNew(ctZ, featureMask)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctZ, ctZ))

					// 2. Sigmoid approximation
					ctZSq, err := btpEval.MulRelinNew(ctZ, ctZ)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctZSq, ctZSq))

					ctZ3, err := btpEval.MulRelinNew(ctZSq, ctZ)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctZ3, ctZ3))

					ctA1Z, err := btpEval.MulNew(ctZ, helrSigmoidA1)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctA1Z, ctA1Z))

					ctA3Z3, err := btpEval.MulNew(ctZ3, helrSigmoidA3)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctA3Z3, ctA3Z3))

					helrAlignLevels(btpEval, ctA1Z, ctA3Z3)
					require.NoError(b, btpEval.Add(ctA1Z, ctA3Z3, ctA1Z))
					ctSig, err := btpEval.AddNew(ctA1Z, helrSigmoidA0)
					require.NoError(b, err)

					// 3. Error: e = sigmoid(z) - y
					ctYc := ctY
					sLvl, yLvl := ctSig.Level(), ctYc.Level()
					if sLvl > yLvl {
						btpEval.DropLevel(ctSig, sLvl-yLvl)
					} else if yLvl > sLvl {
						ctYc = ctYc.Clone()
						btpEval.DropLevel(ctYc, yLvl-sLvl)
					}
					ctErr, err := btpEval.SubNew(ctSig, ctYc)
					require.NoError(b, err)

					// 4. Gradient: g = error * X, then rotate-and-sum over sample dim
					ctXc2 := ctX
					eLvl, x2Lvl := ctErr.Level(), ctXc2.Level()
					tgt2 := helrMinInt(eLvl, x2Lvl)
					if eLvl > tgt2 {
						btpEval.DropLevel(ctErr, eLvl-tgt2)
					}
					if x2Lvl > tgt2 {
						ctXc2 = ctXc2.Clone()
						btpEval.DropLevel(ctXc2, x2Lvl-tgt2)
					}

					ctGrad, err := btpEval.MulRelinNew(ctErr, ctXc2)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctGrad, ctGrad))

					for k := helrFeatures; k < inputLength; k *= 2 {
						ctRot, err := btpEval.RotateNew(ctGrad, k)
						require.NoError(b, err)
						require.NoError(b, btpEval.Add(ctGrad, ctRot, ctGrad))
					}

					// 5. Weight update: W = W - (alpha/n) * grad
					scaledLR := helrLR / float64(samples)
					ctSG, err := btpEval.MulNew(ctGrad, scaledLR)
					require.NoError(b, err)
					require.NoError(b, btpEval.Rescale(ctSG, ctSG))

					for k := helrFeatures; k < inputLength; k *= 2 {
						ctRot, err := btpEval.RotateNew(ctSG, -k)
						require.NoError(b, err)
						require.NoError(b, btpEval.Add(ctSG, ctRot, ctSG))
					}

					wNow, sgLvl := ctW.Level(), ctSG.Level()
					if wNow > sgLvl {
						ctW = ctW.Clone()
						btpEval.DropLevel(ctW, wNow-sgLvl)
					} else if sgLvl > wNow {
						btpEval.DropLevel(ctSG, sgLvl-wNow)
					}
					ctW, err = btpEval.SubNew(ctW, ctSG)
					require.NoError(b, err)

					minLevel := helrMinInt(ctX.Level(), helrMinInt(ctY.Level(), ctW.Level()))
					epochDur := time.Since(epochStart)

					pt := decryptor.DecryptNew(ctW)
					vals := make([]float64, schemeParams.MaxSlots())
					require.NoError(b, encoder.Decode(pt, vals))
					weights := vals[:helrFeatures]
					accuracy := helrAccuracy(features, labels, weights)

					fmt.Printf("  Epoch %2d/%d: accuracy=%.1f%%, min_level=%d, w_level=%d, time=%v\n",
						epoch+1, helrEpochs, accuracy*100, minLevel, ctW.Level(), epochDur)

					// 6. Bootstrap when levels are too low
					const levelsPerEpoch = 6
					if minLevel < levelsPerEpoch && epoch < helrEpochs-1 {
						btpStart := time.Now()
						btpCnt := 0

						if ctX.Level() < levelsPerEpoch {
							ctX, err = btpEval.Bootstrap(ctX)
							require.NoError(b, err)
							btpCnt++
						}
						if ctY.Level() < levelsPerEpoch {
							ctY, err = btpEval.Bootstrap(ctY)
							require.NoError(b, err)
							btpCnt++
						}
						if ctW.Level() < levelsPerEpoch {
							ctW, err = btpEval.Bootstrap(ctW)
							require.NoError(b, err)
							btpCnt++
						}

						btpDur := time.Since(btpStart)
						totalBootstrapDur += btpDur
						bootstrapCount += btpCnt

						newMin := helrMinInt(ctX.Level(), helrMinInt(ctY.Level(), ctW.Level()))
						fmt.Printf("           -> Bootstrapped %d cts: min_level=%d, time=%v\n", btpCnt, newMin, btpDur)
					}
				}

				totalDur := time.Since(trainingStart)

				pt := decryptor.DecryptNew(ctW)
				vals := make([]float64, schemeParams.MaxSlots())
				require.NoError(b, encoder.Decode(pt, vals))
				finalWeights := vals[:helrFeatures]
				finalAcc := helrAccuracy(features, labels, finalWeights)

				btpPct := 0.0
				if totalDur > 0 {
					btpPct = float64(totalBootstrapDur) / float64(totalDur) * 100
				}

				fmt.Printf("  Run %d: total=%v, bootstrap=%v (%.1f%%), compute=%v (%.1f%%), btp_count=%d, accuracy=%.1f%%\n",
					ii, totalDur, totalBootstrapDur, btpPct, totalDur-totalBootstrapDur, 100-btpPct, bootstrapCount, finalAcc*100)

				if origin == 0 {
					dur0 = append(dur0, totalDur)
				} else {
					dur1 = append(dur1, totalDur)
				}
			}
		}

		fmt.Printf("\n===== HELR Results (inputLength=%d, samples=%d) =====\n", inputLength, samples)
		fmt.Println("dur0 (Standard):", dur0)
		fmt.Println("dur1 (CompactAKS):", dur1)
	}
}

// ---- HELR helper functions ----

func helrGenerateDataset(n, d int) ([][]float64, []float64, []float64) {
	rng := rand.New(rand.NewSource(42))
	tw := make([]float64, d)
	for j := range tw {
		tw[j] = rng.NormFloat64()
	}
	feats := make([][]float64, n)
	labs := make([]float64, n)
	for i := 0; i < n; i++ {
		feats[i] = make([]float64, d)
		dot := 0.0
		for j := 0; j < d; j++ {
			feats[i][j] = rng.NormFloat64() * 0.5
			dot += feats[i][j] * tw[j]
		}
		dot += rng.NormFloat64() * 0.1
		if dot > 0 {
			labs[i] = 1.0
		}
	}
	return feats, labs, tw
}

func helrEncrypt(encoder *hefloat.Encoder, encryptor *rlwe.Encryptor, params hefloat.Parameters, values []float64, logSlots int) *rlwe.Ciphertext {
	pt := hefloat.NewPlaintext(params, params.MaxLevel())
	pt.LogDimensions.Cols = logSlots
	if err := encoder.Encode(values, pt); err != nil {
		panic(err)
	}
	ct := hefloat.NewCiphertext(params, 1, params.MaxLevel())
	if err := encryptor.Encrypt(pt, ct); err != nil {
		panic(err)
	}
	return ct
}

func helrAccuracy(features [][]float64, labels []float64, weights []float64) float64 {
	correct := 0
	for i := range features {
		dot := 0.0
		for j := range weights {
			dot += features[i][j] * weights[j]
		}
		pred := 0.0
		if 1.0/(1.0+math.Exp(-dot)) > 0.5 {
			pred = 1.0
		}
		if pred == labels[i] {
			correct++
		}
	}
	return float64(correct) / float64(len(features))
}

func helrAlignLevels(eval *Evaluator, a, b *rlwe.Ciphertext) {
	if a.Level() > b.Level() {
		eval.DropLevel(a, a.Level()-b.Level())
	} else if b.Level() > a.Level() {
		eval.DropLevel(b, b.Level()-a.Level())
	}
}

func helrMinInt(a, b int) int {
	if a < b {
		return a
	}
	return b
}
