package bootstrapping

import (
	"fmt"
	"maps"
	"math"
	"math/big"
	"slices"

	"github.com/Pro7ech/lattigo/he"
	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
)

// Evaluator is a struct to store a memory buffer with the plaintext matrices,
// the polynomial approximation, and the keys for the bootstrapping.
// It is used to evaluate the bootstrapping circuit on single ciphertexts.
type Evaluator struct {
	Parameters
	*hefloat.Evaluator
	*hefloat.DFTEvaluator
	*hefloat.Mod1Evaluator
	*EvaluationKeys

	hefloat.DomainSwitcher

	// [1, x, x^2, x^4, ..., x^N1/2] / (X^N1 +1)
	xPow2N1 []ring.RNSPoly
	// [1, x, x^2, x^4, ..., x^N2/2] / (X^N2 +1)
	xPow2N2 []ring.RNSPoly
	// [1, x^-1, x^-2, x^-4, ..., x^-N2/2] / (X^N2 +1)
	xPow2InvN2 []ring.RNSPoly

	Mod1Parameters     hefloat.Mod1Parameters
	S2CDFTMatrix       *hefloat.DFTMatrix
	C2SDFTMatrix       *hefloat.DFTMatrix
	C2SDFTMatrixBypass *hefloat.DFTMatrix

	SkDebug *rlwe.SecretKey

	HoistingBuffer rlwe.HoistingBuffer
}

// NewEvaluator creates a new Evaluator.
func NewEvaluator(btpParams Parameters, evk *EvaluationKeys) (eval *Evaluator, err error) {

	eval = &Evaluator{}

	paramsN1 := btpParams.ResidualParameters
	paramsN2 := btpParams.BootstrappingParameters

	switch paramsN1.RingType() {
	case ring.Standard:
		if paramsN1.N() != paramsN2.N() && (evk.EvkN1ToN2 == nil || evk.EvkN2ToN1 == nil) {
			return nil, fmt.Errorf("cannot NewBootstrapper: evk.(BootstrappingKeys) is missing EvkN1ToN2 and EvkN2ToN1")
		}
	case ring.ConjugateInvariant:
		if evk.EvkCmplxToReal == nil || evk.EvkRealToCmplx == nil {
			return nil, fmt.Errorf("cannot NewBootstrapper: evk.(BootstrappingKeys) is missing EvkN1ToN2 and EvkN2ToN1")
		}

		var err error
		if eval.DomainSwitcher, err = hefloat.NewDomainSwitcher(paramsN2, evk.EvkCmplxToReal, evk.EvkRealToCmplx); err != nil {
			return nil, fmt.Errorf("cannot NewBootstrapper: hefloat.NewDomainSwitcher: %w", err)
		}

		// The switch to standard to conjugate invariant multiplies the scale by 2
		btpParams.S2C.Scaling = new(big.Float).SetFloat64(0.5)
	}

	eval.Parameters = btpParams

	if paramsN1.N() != paramsN2.N() {
		eval.xPow2N1 = he.GenXPow2NTT(paramsN1.RingQ().AtLevel(0), paramsN2.LogN(), false)
		eval.xPow2N2 = he.GenXPow2NTT(paramsN2.RingQ().AtLevel(0), paramsN2.LogN(), false)
		eval.xPow2InvN2 = he.GenXPow2NTT(paramsN2.RingQ(), paramsN2.LogN(), true)
	}

	ghsAdjustment := 0
	if btpParams.CompactAKS {
		// CompactAKS skips the rescaling of the first two layers.
		ghsAdjustment = 2
	} else if btpParams.C2S.AggregatedFirstLayer {
		// LCR+AKS ([56]) conserves the level of the first layer only.
		ghsAdjustment = 1
	}
	switch btpParams.CircuitOrder {
	case ModUpThenEncode:

		if btpParams.C2S.LevelQ-btpParams.C2S.Depth(true)+ghsAdjustment != btpParams.Mod1.LevelQ {
			return nil, fmt.Errorf("starting level and depth of C2S inconsistent starting level of Mod1")
		}

		if btpParams.Mod1.LevelQ-btpParams.Mod1.Depth() != btpParams.S2C.LevelQ {
			return nil, fmt.Errorf("starting level and depth of Mod1 inconsistent starting level of C2S")
		}
	case DecodeThenModUp:
		if btpParams.BootstrappingParameters.MaxLevel()-btpParams.C2S.Depth(true)+ghsAdjustment != btpParams.Mod1.LevelQ {
			return nil, fmt.Errorf("starting level and depth of Mod1 inconsistent starting level of C2S")
		}
	case Custom:
	default:
		return nil, fmt.Errorf("invalid CircuitOrder value")
	}

	if err = eval.initialize(btpParams); err != nil {
		return
	}

	if err = eval.checkKeys(evk); err != nil {
		return
	}

	params := btpParams.BootstrappingParameters

	eval.EvaluationKeys = evk

	eval.Evaluator = hefloat.NewEvaluator(params, evk)

	if btpParams.CompactAKS {
		eval.Evaluator.AddNTTIndex(eval.GaloisElementsForCompactAKSFull(params))
	}

	eval.DFTEvaluator = hefloat.NewDFTEvaluator(params, eval.Evaluator)
	// eval.DFTEvaluator.EvaluatorForDFT.AddNTTIndex(eval.GaloisElements(params))

	// Set CompactAKS keys if available
	if evk.EvkCompactAKS != nil && len(evk.EvkCompactAKS) > 0 {
		eval.DFTEvaluator.CompactAKSEvks = evk.EvkCompactAKS
	}

	if evk.EvkAggregatedCtSBypassKeys != nil && len(evk.EvkAggregatedCtSBypassKeys) > 0 {
		eval.DFTEvaluator.AggregatedCtSBypassKeys = evk.EvkAggregatedCtSBypassKeys
	}

	if evk.EvkAggregatedGaloisKeys != nil && len(evk.EvkAggregatedGaloisKeys) > 0 {
		eval.DFTEvaluator.AggregatedGaloisKeys = evk.EvkAggregatedGaloisKeys
	}

	if evk.EvkAggregatedFirstLayer != nil && len(evk.EvkAggregatedFirstLayer) > 0 {
		eval.DFTEvaluator.AggregatedFirstLayerKeys = evk.EvkAggregatedFirstLayer
	}

	// for the second matrix, apply inverse galois transformation
	// if eval.CompactAKS && len(eval.C2SDFTMatrix.Matrices) > 1 {
	// 	// rQ := params.RingQ()
	// 	// rP := params.RingP()
	// 	paramsRLWE := eval.BootstrappingParameters.GetRLWEParameters()
	// 	matrix := eval.C2SDFTMatrix.Matrices[1]
	// 	keys := slices.Collect(maps.Keys(matrix.Vec))
	// 	slices.Sort(keys)
	// 	fmt.Println("keys:", keys)
	// 	for _, k := range keys {
	// 		slots := 1 << matrix.LogDimensions.Cols
	// 		k &= (slots - 1)
	// 		galEl := paramsRLWE.GaloisElement(k)
	// 		invGalEl := paramsRLWE.ModInvGaloisElement(galEl)
	// 		diagonal := matrix.Vec[k]

	// 		invIdx := eval.EvaluatorForLinearTransformation.AutomorphismIndex(invGalEl)
	// 		if len(invIdx) == 0 {
	// 			panic("invIdx is empty")
	// 			// if invIdx, err = ring.AutomorphismNTTIndex(params.N(), params.RingQ().NthRoot(), invGalEl); err != nil {
	// 			// 	// Sanity check, this error should not happen.
	// 			// 	panic(err)
	// 			// }
	// 		}
	// 		// rQ.AutomorphismNTTWithIndex(diagonal.Q, invIdx, diagonal.Q)
	// 		// if rP != nil {
	// 		// 	rP.AutomorphismNTTWithIndex(diagonal.P, invIdx, diagonal.P)
	// 		// }
	// 		fmt.Println("diagonal.Q:", diagonal.Q[0][:5])
	// 		fmt.Println("diagonal.P:", diagonal.P[0][:5])
	// 		fmt.Println("--------------------------------")
	// 	}
	// }

	eval.DFTEvaluator.TraceEvaluator = eval.Evaluator.Evaluator

	eval.Mod1Evaluator = hefloat.NewMod1Evaluator(eval.Evaluator, hefloat.NewPolynomialEvaluator(params, eval.Evaluator), eval.Mod1Parameters)

	eval.HoistingBuffer = eval.Evaluator.NewHoistingBuffer(params.MaxLevelQ(), params.MaxLevelP())

	eval.PrecomputeMergeDiagonalPlaintexts()

	return
}

func (eval Evaluator) PrecomputeMergeDiagonalPlaintexts() (err error) {
	rots := make([]int, 0)
	logN := eval.BootstrappingParameters.LogN()
	cols := eval.LogMaxDimensions().Cols

	for i, matrix := range eval.C2SDFTMatrix.Matrices {
		if !matrix.SparselyPacked || matrix.BabyStep == 0 {
			continue
		}

		index, _, _, rotN3 := matrix.TSBSGSIndex()
		keys := slices.Collect(maps.Keys(index))
		slices.Sort(keys)

		logN3 := int(math.Ceil(math.Log2(float64(len(rotN3)))))
		logGap := logN - 1 - cols - logN3
		if i+1 == len(eval.C2SDFTMatrix.Matrices) {
			logGap -= 1
		}
		for rot := range rotN3 {
			rots = append(rots, rot*(1<<logGap))
		}

		isLastCtS := i == len(eval.C2SDFTMatrix.Matrices)-1
		for _, j := range keys {
			for i, bstsIdx := range index[j] {
				ptIdx := make(map[int]ring.Point)
				for _, k := range bstsIdx {
					ptIdx[k] = matrix.Vec[k+i+j]
				}

				targetPt := matrix.PackedVec[i+j]
				he.MergeDiagonalPlaintexts(eval.EvaluatorForLinearTransformation, matrix.LogDimensions.Cols, i, rotN3, isLastCtS, ptIdx, &targetPt)
			}
		}
	}

	for i, matrix := range eval.S2CDFTMatrix.Matrices {
		if !matrix.SparselyPacked || matrix.BabyStep == 0 {
			continue
		}

		index, _, _, rotN3 := matrix.TSBSGSIndex()
		keys := slices.Collect(maps.Keys(index))
		slices.Sort(keys)
		logN3 := int(math.Ceil(math.Log2(float64(len(rotN3)))))
		logGap := logN - 1 - cols - logN3
		if i == 0 {
			logGap -= 1
		}
		for rot := range rotN3 {
			rots = append(rots, rot*(1<<logGap))
		}

		isFirstStC := i == 0
		for _, j := range keys {
			for i, bstsIdx := range index[j] {
				ptIdx := make(map[int]ring.Point)
				for _, k := range bstsIdx {
					ptIdx[k] = matrix.Vec[k+i+j]
				}

				targetPt := matrix.PackedVec[i+j]
				he.MergeDiagonalPlaintexts(eval.EvaluatorForLinearTransformation, matrix.LogDimensions.Cols, i, rotN3, isFirstStC, ptIdx, &targetPt)
			}
		}
	}
	// construct for monomials
	eval.DFTEvaluator.PrecomputeMonomials(rots)
	return
}

// ShallowCopy creates a shallow copy of this Evaluator in which all the read-only data-structures are
// shared with the receiver and the temporary buffers are reallocated. The receiver and the returned
// Evaluator can be used concurrently.
func (eval Evaluator) ShallowCopy() *Evaluator {

	heEvaluator := eval.Evaluator.ShallowCopy()

	paramsN1 := eval.ResidualParameters
	paramsN2 := eval.BootstrappingParameters

	var DomainSwitcher hefloat.DomainSwitcher
	if paramsN1.RingType() == ring.ConjugateInvariant {
		var err error
		if DomainSwitcher, err = hefloat.NewDomainSwitcher(paramsN2, eval.EvkCmplxToReal, eval.EvkRealToCmplx); err != nil {
			panic(fmt.Errorf("cannot NewBootstrapper: hefloat.NewDomainSwitcher: %w", err))
		}
	}

	return &Evaluator{
		Parameters:         eval.Parameters,
		EvaluationKeys:     eval.EvaluationKeys,
		Mod1Parameters:     eval.Mod1Parameters,
		S2CDFTMatrix:       eval.S2CDFTMatrix,
		C2SDFTMatrix:       eval.C2SDFTMatrix,
		C2SDFTMatrixBypass: eval.C2SDFTMatrixBypass,
		Evaluator:          heEvaluator,
		xPow2N1:            eval.xPow2N1,
		xPow2N2:            eval.xPow2N2,
		xPow2InvN2:         eval.xPow2InvN2,
		DomainSwitcher:     DomainSwitcher,
		DFTEvaluator:       hefloat.NewDFTEvaluator(paramsN2, heEvaluator),
		Mod1Evaluator:      hefloat.NewMod1Evaluator(heEvaluator, hefloat.NewPolynomialEvaluator(paramsN2, heEvaluator), eval.Mod1Parameters),
		HoistingBuffer:     heEvaluator.NewHoistingBuffer(paramsN2.MaxLevelQ(), paramsN2.MaxLevelP()),
		SkDebug:            eval.SkDebug,
	}
}

// CheckKeys checks if all the necessary keys are present in the instantiated Evaluator
func (eval Evaluator) checkKeys(evk *EvaluationKeys) (err error) {

	if _, err = evk.GetRelinearizationKey(); err != nil {
		return
	}

	if eval.CompactAKS {
		for _, galEl := range eval.GaloisElementsForCompactAKS(eval.BootstrappingParameters) {
			if _, err = evk.GetGaloisKey(galEl); err != nil {
				return
			}
		}
	} else {
		for _, galEl := range eval.GaloisElements(eval.BootstrappingParameters) {
			if _, err = evk.GetGaloisKey(galEl); err != nil {
				return
			}
		}
	}

	if evk.EvkDenseToSparse == nil && eval.EphemeralSecretWeight != 0 {
		return fmt.Errorf("rlwe.EvaluationKey key dense to sparse is nil")
	}

	if evk.EvkSparseToDense == nil && eval.EphemeralSecretWeight != 0 {
		return fmt.Errorf("rlwe.EvaluationKey key sparse to dense is nil")
	}

	return
}

func (eval *Evaluator) initialize(btpParams Parameters) (err error) {

	eval.Parameters = btpParams
	params := btpParams.BootstrappingParameters

	if eval.Mod1Parameters, err = hefloat.NewMod1ParametersFromLiteral(params, btpParams.Mod1); err != nil {
		return
	}

	// Correcting factor for approximate division by Q
	// The second correcting factor for approximate multiplication by Q is included in the coefficients of the EvalMod polynomials
	qDiff := eval.Mod1Parameters.QDiff

	// If the scale used during the EvalMod step is smaller than Q0, then we cannot increase the scale during
	// the EvalMod step to get a free division by MessageRatio, and we need to do this division (totally or partly)
	// during the CoeffstoSlots step
	qDiv := eval.Mod1Parameters.ScalingFactor().Float64() / math.Exp2(math.Round(math.Log2(float64(params.Q()[0]))))

	// Sets qDiv to 1 if there is enough room for the division to happen using scale manipulation.
	if qDiv > 1 {
		qDiv = 1
	}

	encoder := hefloat.NewEncoder(params)

	// CoeffsToSlots vectors
	// Change of variable for the evaluation of the Chebyshev polynomial + cancelling factor for the DFT and SubSum + eventual scaling factor for the double angle formula

	scale := eval.BootstrappingParameters.DefaultScale().Float64()
	offset := eval.Mod1Parameters.ScalingFactor().Float64() / eval.Mod1Parameters.MessageRatio()

	C2SScaling := new(big.Float).SetFloat64(qDiv / (eval.Mod1Parameters.Mod1Interval() * qDiff))

	if btpParams.C2S.Scaling == nil {
		eval.C2S.Scaling = C2SScaling
	} else {
		eval.C2S.Scaling = new(big.Float).Mul(btpParams.C2S.Scaling, C2SScaling)
	}

	StCScaling := new(big.Float).SetFloat64(scale / offset)

	if eval.EvalRound {
		C2SBypass := eval.GetC2SBypass()
		C2SBypass.Scaling = new(big.Float).SetFloat64(qDiv)

		if btpParams.CompactAKS {
			if eval.C2SDFTMatrixBypass, err = hefloat.NewDFTMatrixFromLiteralNoBSGS(params, C2SBypass, encoder); err != nil {
				return
			}
		} else {
			if eval.C2SDFTMatrixBypass, err = hefloat.NewDFTMatrixFromLiteral(params, C2SBypass, encoder); err != nil {
				return
			}
		}

	}

	if btpParams.S2C.Scaling == nil {
		eval.S2C.Scaling = StCScaling
	} else {
		eval.S2C.Scaling = new(big.Float).Mul(btpParams.S2C.Scaling, StCScaling)
	}

	if btpParams.CompactAKS {
		// Plain constructor: the aggregated-hybrid kernel uses the ordinary matrix scales
		// (only the compact AKS constructor rewrites them to the auxiliary-modulus scale).
		if eval.C2SDFTMatrix, err = hefloat.NewDFTMatrixFromLiteral(params, eval.C2S, encoder); err != nil {
			return
		}
		// if eval.C2SDFTMatrix, err = hefloat.NewDFTMatrixFromLiteralNoBSGS(params, eval.C2S, encoder); err != nil {
		// 	return
		// }
	} else if eval.C2S.OverModRaise {
		if eval.C2SDFTMatrix, err = hefloat.NewDFTMatrixFromLiteralNoBSGS(params, eval.C2S, encoder); err != nil {
			return
		}
	} else if eval.C2S.AggregatedFirstLayer {
		if eval.C2SDFTMatrix, err = hefloat.NewDFTMatrixFromLiteral(params, eval.C2S, encoder); err != nil {
			return
		}
		// Level-conserving rescaling (only the first layer takes part): the first key switch
		// does not consume a level, so every CtS matrix sits one level below what the (+1)
		// LCR chain would otherwise suggest, and the ModUp target drops accordingly. Doing it
		// here rather than on the parameters keeps the chain and the scale bookkeeping intact.
		for _, m := range eval.C2SDFTMatrix.Matrices {
			if m.LevelQ > 0 {
				m.LevelQ--
			}
		}

		// The [PKC:LCRandAKS] arrangement multiplies by pt.P as well, but none of the matrix
		// constructors fills the P basis. The diagonal values are below the auxiliary primes,
		// so they can be obtained by transforming the Q representation back to coefficients
		// and NTT-ing it in the P basis.
		rQ := params.RingQ()
		rP := params.RingP()
		for _, m := range eval.C2SDFTMatrix.Matrices {
			levelQ, levelP := m.LevelQ, m.LevelP
			for _, pt := range m.Vec {
				if pt.P.Level() >= 0 && pt.P.N() != 0 {
					continue
				}
				tmp := rQ.NewRNSPoly()
				rQ.AtLevel(levelQ).INTT(pt.Q, tmp)
				pt.P = rP.AtLevel(levelP).NewRNSPoly()
				rP.AtLevel(levelP).NTT(tmp, pt.P)
			}
		}
	} else {
		if eval.C2SDFTMatrix, err = hefloat.NewDFTMatrixFromLiteral(params, eval.C2S, encoder); err != nil {
			return
		}
	}

	if eval.S2CDFTMatrix, err = hefloat.NewDFTMatrixFromLiteral(params, eval.S2C, encoder); err != nil {
		return
	}

	encoder = nil // For the GC

	return
}
