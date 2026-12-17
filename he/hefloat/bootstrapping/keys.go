package bootstrapping

import (
	"fmt"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils/structs"
)

// EvaluationKeys is a struct storing the different
// evaluation keys required by the bootstrapper.
type EvaluationKeys struct {

	// EvkN1ToN2 is the evaluation key to switch from the residual parameters'
	// ring degree (N1) to the bootstrapping parameters' ring degree (N2)
	EvkN1ToN2 *rlwe.EvaluationKey

	// EvkN2ToN1 is the evaluation key to switch from the bootstrapping parameters'
	// ring degree (N2) to the residual parameters' ring degree (N1)
	EvkN2ToN1 *rlwe.EvaluationKey

	// EvkRealToCmplx is the evaluation key to switch from the standard ring to the
	// conjugate invariant ring.
	EvkRealToCmplx *rlwe.EvaluationKey

	// EvkCmplxToReal is the evaluation key to switch from the conjugate invariant
	// ring to the standard ring.
	EvkCmplxToReal *rlwe.EvaluationKey

	// EvkDenseToSparse is the evaluation key to switch
	// from the dense secret to the sparse secret.
	// https://eprint.iacr.org/2022/024
	EvkDenseToSparse *rlwe.EvaluationKey

	// EvkSparseToDense is the evaluation key to switch
	// from the sparse secret to the dense secret.
	// https://eprint.iacr.org/2022/024
	EvkSparseToDense *rlwe.EvaluationKey

	// EvkCompactAKS is the CompactAKS keys for the first CoeffsToSlots matrix.
	// These keys enable CompactAKS rescaling during aggregated key-switching.
	EvkCompactAKS structs.Map[uint64, rlwe.VectorQP]

	EvkAggregatedCtSBypassKeys structs.Map[uint64, rlwe.VectorQP]

	EvkAggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey]

	// EvkAggregatedFirstLayer is the aggregated hybrid key set for the *first* CtS matrix,
	// i.e. the [PKC:LCRandAKS] arrangement (diagonal in the key, full P/p_0) on layer 1.
	EvkAggregatedFirstLayer structs.Map[uint64, rlwe.GaloisKey]

	// MemEvaluationKeySet is the evaluation key set storing the relinearization
	// key and the Galois keys necessary for the bootstrapping circuit.
	*rlwe.MemEvaluationKeySet
}

// BinarySize returns the total binary size of the bootstrapper's keys.
func (b EvaluationKeys) BinarySize() (dLen int) {
	if b.EvkN1ToN2 != nil {
		dLen += b.EvkN1ToN2.BinarySize()
	}

	if b.EvkN2ToN1 != nil {
		dLen += b.EvkN2ToN1.BinarySize()
	}

	if b.EvkRealToCmplx != nil {
		dLen += b.EvkRealToCmplx.BinarySize()
	}

	if b.EvkCmplxToReal != nil {
		dLen += b.EvkCmplxToReal.BinarySize()
	}

	if b.EvkDenseToSparse != nil {
		dLen += b.EvkDenseToSparse.BinarySize()
	}

	if b.EvkSparseToDense != nil {
		dLen += b.EvkSparseToDense.BinarySize()
	}

	if b.MemEvaluationKeySet != nil {
		dLen += b.MemEvaluationKeySet.BinarySize()
	}

	return
}

// GenEvaluationKeys generates the bootstrapping evaluation keys, which include:
//
// - If the bootstrapping parameters' ring degree > residual parameters' ring degree:
//   - An evaluation key to switch from the residual parameters' ring to the bootstrapping parameters' ring
//   - An evaluation key to switch from the bootstrapping parameters' ring to the residual parameters' ring
//
// - If the residual parameters use the Conjugate Invariant ring:
//   - An evaluation key to switch from the conjugate invariant ring to the standard ring
//   - An evaluation key to switch from the standard ring to the conjugate invariant ring
//
// - The core bootstrapping circuit evaluation keys:
//   - Relinearization key
//   - Galois keys
//   - The encapsulation evaluation keys (https://eprint.iacr.org/2022/024)
//
// Note:
//   - These evaluation keys are generated under an ephemeral secret key skN2 using the distribution
//     specified in the bootstrapping parameters.
//   - The ephemeral key used to generate the bootstrapping keys is returned by this method for debugging purposes.
//   - !WARNING! The bootstrapping parameters use their own and independent cryptographic parameters (i.e. float.Parameters)
//     and it is the user's responsibility to ensure that these parameters meet the target security and tweak them if necessary.
func (p Parameters) GenEvaluationKeys(skN1 *rlwe.SecretKey) (btpkeys *EvaluationKeys, skN2 *rlwe.SecretKey, err error) {

	var EvkN1ToN2, EvkN2ToN1 *rlwe.EvaluationKey
	var EvkRealToCmplx *rlwe.EvaluationKey
	var EvkCmplxToReal *rlwe.EvaluationKey
	paramsN2 := p.BootstrappingParameters

	kgen := rlwe.NewKeyGenerator(paramsN2)

	if p.ResidualParameters.N() != paramsN2.N() {
		// If the ring degree do not match
		// (if the residual parameters are Conjugate Invariant, N1 = N2/2)
		skN2 = kgen.GenSecretKeyNew()

		if p.ResidualParameters.RingType() == ring.ConjugateInvariant {
			EvkCmplxToReal, EvkRealToCmplx = kgen.GenEvaluationKeysForRingSwapNew(skN2, skN1)
		} else {
			EvkN1ToN2 = kgen.GenEvaluationKeyNew(skN1, skN2)
			EvkN2ToN1 = kgen.GenEvaluationKeyNew(skN2, skN1)
		}

	} else {

		rQ := paramsN2.RingQ()
		rP := paramsN2.RingP()

		// Else, keeps the same secret, but extends to the full modulus of the bootstrapping parameters.
		skN2 = rlwe.NewSecretKey(paramsN2)
		buff := rQ.NewRNSPoly()

		// Extends basis Q0 -> QL * P
		paramsN2.RingQ().AtLevel(0).INTT(skN1.Q, buff)
		paramsN2.RingQ().AtLevel(0).IMForm(buff, buff)
		ring.ExtendBasisSmallNorm(rQ[0].Modulus, rQ.ModuliChain(), buff, skN2.Q)
		ring.ExtendBasisSmallNorm(rQ[0].Modulus, rP.ModuliChain(), buff, skN2.P)
		rQ.NTT(skN2.Q, skN2.Q)
		rQ.MForm(skN2.Q, skN2.Q)
		rP.NTT(skN2.P, skN2.P)
		rP.MForm(skN2.P, skN2.P)
	}

	if p.CompactAKS || p.C2S.AggregatedFirstLayer {
		// For CompactAKS / LCR+AKS, we need to generate keys with the C2S matrix
		// Create a temporary evaluator to get the C2S matrix
		tempEval := &Evaluator{}
		if err = tempEval.initialize(p); err != nil {
			return nil, nil, fmt.Errorf("cannot initialize temporary evaluator for CompactAKS keys: %w", err)
		}

		EvkDenseToSparse, EvkSparseToDense, EvkCompactAKS, EvkAggregatedCtSBypassKeys := p.GenEncapsulationEvaluationAndCompactAKSKeysNew(skN2, tempEval.C2SDFTMatrix, tempEval.C2SDFTMatrixBypass)

		var aggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey]
		if p.C2S.AggregatedSecondLevel {
			aggregatedGaloisKeys = p.GenAggregatedGaloisKeysNew(skN2, tempEval.C2SDFTMatrix)
		}
		var aggregatedFirstLayer structs.Map[uint64, rlwe.GaloisKey]
		fmt.Printf("[keys] p.C2S.AggregatedFirstLayer=%v\n", p.C2S.AggregatedFirstLayer)
		if p.C2S.AggregatedFirstLayer {
			aggregatedFirstLayer = p.GenAggregatedGaloisKeysNewAt(skN2, tempEval.C2SDFTMatrix, 0)
			fmt.Printf("[keys] firstLayer aggregated keys=%d\n", len(aggregatedFirstLayer))
		}
		rlk := kgen.GenRelinearizationKeyNew(skN2)
		galEls := p.GaloisElementsForCompactAKS(paramsN2)
		if !p.CompactAKS {
			// LCR+AKS only replaces the first layer, the remaining layers still use the
			// ordinary rotations.
			galEls = p.GaloisElements(paramsN2)
		}
		gks := kgen.GenGaloisKeysNew(append(galEls, paramsN2.GaloisElementForComplexConjugation()), skN2)

		return &EvaluationKeys{
			EvkN1ToN2:                  EvkN1ToN2,
			EvkN2ToN1:                  EvkN2ToN1,
			EvkRealToCmplx:             EvkRealToCmplx,
			EvkCmplxToReal:             EvkCmplxToReal,
			MemEvaluationKeySet:        rlwe.NewMemEvaluationKeySet(rlk, gks...),
			EvkDenseToSparse:           EvkDenseToSparse,
			EvkSparseToDense:           EvkSparseToDense,
			EvkCompactAKS:              EvkCompactAKS,
			EvkAggregatedCtSBypassKeys: EvkAggregatedCtSBypassKeys,
			EvkAggregatedGaloisKeys:    aggregatedGaloisKeys,
			EvkAggregatedFirstLayer:    aggregatedFirstLayer,
		}, skN2, nil
	} else {
		EvkDenseToSparse, EvkSparseToDense := p.GenEncapsulationEvaluationKeysNew(skN2)

		var aggregatedFirstLayer structs.Map[uint64, rlwe.GaloisKey]
		if p.C2S.AggregatedFirstLayer {
			tempEval := &Evaluator{}
			if err = tempEval.initialize(p); err != nil {
				return nil, nil, fmt.Errorf("cannot initialize temporary evaluator for LCR+AKS first-layer keys: %w", err)
			}
			aggregatedFirstLayer = p.GenAggregatedGaloisKeysNewAt(skN2, tempEval.C2SDFTMatrix, 0)
			fmt.Printf("[keys] firstLayer aggregated keys=%d\n", len(aggregatedFirstLayer))
		}

		rlk := kgen.GenRelinearizationKeyNew(skN2)
		gks := kgen.GenGaloisKeysNew(append(p.GaloisElements(paramsN2), paramsN2.GaloisElementForComplexConjugation()), skN2)

		// The aggregated hybrid key set must also live in the evaluation key set: that is where
		// the evaluator registers the automorphism indices (galEl and its inverse) that
		// MultiplyByDiagMatrixAggregatedHybridKeySwitching looks up.
		for _, gk := range aggregatedFirstLayer {
			gks = append(gks, gk)
		}

		return &EvaluationKeys{
			EvkN1ToN2:               EvkN1ToN2,
			EvkN2ToN1:               EvkN2ToN1,
			EvkRealToCmplx:          EvkRealToCmplx,
			EvkCmplxToReal:          EvkCmplxToReal,
			MemEvaluationKeySet:     rlwe.NewMemEvaluationKeySet(rlk, gks...),
			EvkDenseToSparse:        EvkDenseToSparse,
			EvkSparseToDense:        EvkSparseToDense,
			EvkAggregatedFirstLayer: aggregatedFirstLayer,
		}, skN2, nil
	}
}

// GenEncapsulationEvaluationKeysNew generates the low level encapsulation EvaluationKeys for the bootstrapping.
func (p Parameters) GenEncapsulationEvaluationKeysNew(skDense *rlwe.SecretKey) (EvkDenseToSparse, EvkSparseToDense *rlwe.EvaluationKey) {

	params := p.BootstrappingParameters

	if p.EphemeralSecretWeight == 0 {
		return
	}

	paramsSparse, _ := rlwe.NewParametersFromLiteral(rlwe.ParametersLiteral{
		LogN: params.LogN(),
		Q:    params.Q()[:1],
		P:    params.P()[:1],
	})

	kgenSparse := rlwe.NewKeyGenerator(paramsSparse)
	kgenDense := rlwe.NewKeyGenerator(params)
	skSparse := kgenSparse.GenSecretKeyWithHammingWeightNew(p.EphemeralSecretWeight)

	EvkDenseToSparse = kgenDense.GenEvaluationKeyNew(skDense, skSparse)
	EvkSparseToDense = kgenDense.GenEvaluationKeyNew(skSparse, skDense)
	return
}

// GenEncapsulationEvaluationAndCompactAKSKeysNew generates the low level encapsulation EvaluationKeys for the bootstrapping,
// including CompactAKS keys for the first CoeffsToSlots matrix.
// It returns:
//   - EvkDenseToSparse: evaluation key to switch from dense to sparse secret
//   - EvkSparseToDense: evaluation key to switch from sparse to dense secret
//   - EvkCompactAKS: CompactAKS keys for the first C2S matrix
//     Enc(skDense, P * m * skSparse / q_L), forall m in diagonal matrices
func (p Parameters) GenEncapsulationEvaluationAndCompactAKSKeysNew(skDense *rlwe.SecretKey, c2sMatrix, c2sMatrixBypass *hefloat.DFTMatrix) (EvkDenseToSparse, EvkSparseToDense *rlwe.EvaluationKey, EvkCompactAKS, EvkAggregatedCtSBypassKeys structs.Map[uint64, rlwe.VectorQP]) {

	params := p.BootstrappingParameters
	ringQ := params.RingQ()
	ringP := params.RingP()

	if p.EphemeralSecretWeight == 0 {
		return
	}

	sparseLevel := 0
	paramsSparse, _ := rlwe.NewParametersFromLiteral(rlwe.ParametersLiteral{
		LogN: params.LogN(),
		Q:    params.Q()[:sparseLevel+1],
		P:    params.P()[:sparseLevel+1],
	})

	kgenSparse := rlwe.NewKeyGenerator(paramsSparse)
	kgenDense := rlwe.NewKeyGenerator(params)
	skSparse := kgenSparse.GenSecretKeyWithHammingWeightNew(p.EphemeralSecretWeight)

	skSparseCoeffs := rlwe.NewSecretKey(paramsSparse)
	skSparseCoeffs.Q.CopyLvl(sparseLevel, &skSparse.Q)
	skSparseCoeffs.P.CopyLvl(sparseLevel, &skSparse.P)
	ringQ.AtLevel(sparseLevel).IMForm(skSparseCoeffs.Q, skSparseCoeffs.Q)
	ringQ.AtLevel(sparseLevel).INTT(skSparseCoeffs.Q, skSparseCoeffs.Q)

	levelQ := params.RingQ().Level()
	levelP := params.MaxLevelP()
	skSparseQP := &rlwe.SecretKey{Point: *ring.NewPoint(params.N(), levelQ, levelP)}

	// Modup from q to Q
	Q := ringQ.ModuliChain()
	q := Q[0]
	BRCQ := ringQ.BRedConstants()

	var coeff, tmp, pos, neg uint64

	N := ringQ.N()

	// ModUp q->Q for ctIn[0] centered around q
	for j := 0; j < N; j++ {

		coeff = skSparseCoeffs.Q.At(0)[j]
		pos, neg = 1, 0
		if coeff >= (q >> 1) {
			coeff = q - coeff
			pos, neg = 0, 1
		}

		skSparseQP.Q.At(0)[j] = skSparseCoeffs.Q.At(0)[j]
		for i := 1; i < levelQ+1; i++ {
			tmp = ring.BRedAdd(coeff, Q[i], BRCQ[i])
			skSparseQP.Q.At(i)[j] = tmp*pos + (Q[i]-tmp)*neg
		}
	}

	ringQ.NTT(skSparseQP.Q, skSparseQP.Q)
	ringQ.MForm(skSparseQP.Q, skSparseQP.Q)

	EvkDenseToSparse = kgenDense.GenEvaluationKeyNew(skDense, skSparse)
	EvkSparseToDense = kgenDense.GenEvaluationKeyNew(skSparse, skDense)

	// calculate `(-a * rot(skDense) + P * m * skSparse / q_L + e, a)` for the first layer
	EvkCompactAKS = make(structs.Map[uint64, rlwe.VectorQP])
	EvkAggregatedCtSBypassKeys = make(structs.Map[uint64, rlwe.VectorQP])

	// LCR+AKS ([56]) key-switches with the full auxiliary modulus P, so the rescaling by q_L
	// can be folded into the key and the level is conserved.
	fullP := p.C2S.AggregatedFirstLayer
	levelConserved := p.C2S.AggregatedFirstLayer

	// Get the first matrix from C2S
	if c2sMatrix != nil && len(c2sMatrix.Matrices) > 0 {
		firstMatrix := c2sMatrix.Matrices[0]

		for rot, diagonal := range firstMatrix.Vec {
			// perform rotate(diagonal)
			galEl := params.GaloisElement(rot)
			invGalEl := params.ModInvGaloisElement(galEl)

			// Create a new point for the rotated diagonal, at the diagonal's own level: after
			// level-conserving rescaling the matrix sits one level below the chain top.
			// The rotation loop runs over the ring level and indexes both polynomials, so the
			// output is allocated at the top level and the ring is dropped to the diagonal's.
			lq := diagonal.Q.Level()
			lp := levelP
			if len(diagonal.P) > 0 && diagonal.P.Level() < lp {
				lp = diagonal.P.Level()
			}
			matVec := ring.NewPoint(N, levelQ, levelP)
			ringQ.AtLevel(lq).AutomorphismNTT(diagonal.Q, invGalEl, matVec.Q)
			if lp >= 0 && len(diagonal.P) > 0 {
				ringP.AtLevel(lp).AutomorphismNTT(diagonal.P, invGalEl, matVec.P)
			}

			// perform rotate(denseKey)
			rotatedSkDense := &rlwe.SecretKey{Point: *ring.NewPoint(N, levelQ, levelP)}
			ringQ.AutomorphismNTT(skDense.Q, invGalEl, rotatedSkDense.Q)
			if levelP >= 0 {
				ringP.AutomorphismNTT(skDense.P, invGalEl, rotatedSkDense.P)
			}

			// Create Plaintext from matVec
			matVecPlaintext := &rlwe.Plaintext{Point: matVec}

			// evk in Enc_{rot(skDense, invGalEl)}(rot(m, invGalEl) * skSparse)
			evk := kgenDense.GenAggregatedCompactAKSKeyNew(skSparseQP, rotatedSkDense, matVecPlaintext, true, fullP, levelConserved)
			EvkCompactAKS[galEl] = &evk
		}
	}

	// LCR+AKS ([56]) uses the first matrix of the CoeffsToSlots itself.
	if p.C2S.AggregatedFirstLayer && c2sMatrix != nil && len(c2sMatrix.Matrices) > 0 {
		firstMatrix := c2sMatrix.Matrices[0]
		bypassLevel := c2sMatrix.LevelQ
		for rot, diagonal := range firstMatrix.Vec {
			galEl := params.GaloisElement(rot)
			invGalEl := params.ModInvGaloisElement(galEl)

			matVec := ring.NewPoint(N, levelQ, levelP)
			ringQ.AtLevel(bypassLevel).AutomorphismNTT(diagonal.Q, invGalEl, matVec.Q)
			if levelP >= 0 && len(diagonal.P) > 0 {
				ringP.AutomorphismNTT(diagonal.P, invGalEl, matVec.P)
			}

			rotatedSkDense := &rlwe.SecretKey{Point: *ring.NewPoint(N, levelQ, levelP)}
			ringQ.AtLevel(bypassLevel).AutomorphismNTT(skDense.Q, invGalEl, rotatedSkDense.Q)
			if levelP >= 0 {
				ringP.AutomorphismNTT(skDense.P, invGalEl, rotatedSkDense.P)
			}

			matVecPlaintext := &rlwe.Plaintext{Point: matVec}
			evk := kgenDense.GenAggregatedCompactAKSKeyNew(skSparseQP, rotatedSkDense, matVecPlaintext, false, fullP, levelConserved)
			EvkAggregatedCtSBypassKeys[galEl] = &evk
		}
	}

	if c2sMatrixBypass != nil && len(c2sMatrixBypass.Matrices) > 0 {
		firstMatrix := c2sMatrixBypass.Matrices[0]
		bypassLevel := c2sMatrixBypass.LevelQ
		for rot, diagonal := range firstMatrix.Vec {
			galEl := params.GaloisElement(rot)
			invGalEl := params.ModInvGaloisElement(galEl)

			matVec := ring.NewPoint(N, levelQ, levelP)
			ringQ.AtLevel(bypassLevel).AutomorphismNTT(diagonal.Q, invGalEl, matVec.Q)
			if levelP >= 0 {
				ringP.AutomorphismNTT(diagonal.P, invGalEl, matVec.P)
			}

			rotatedSkDense := &rlwe.SecretKey{Point: *ring.NewPoint(N, levelQ, levelP)}
			ringQ.AtLevel(bypassLevel).AutomorphismNTT(skDense.Q, invGalEl, rotatedSkDense.Q)
			if levelP >= 0 {
				ringP.AutomorphismNTT(skDense.P, invGalEl, rotatedSkDense.P)
			}

			matVecPlaintext := &rlwe.Plaintext{Point: matVec}
			evk := kgenDense.GenAggregatedCompactAKSKeyNew(skSparseQP, rotatedSkDense, matVecPlaintext, false, fullP, levelConserved)
			EvkAggregatedCtSBypassKeys[galEl] = &evk
		}
	}

	return
}

func (p Parameters) GenAggregatedGaloisKeysNew(sk *rlwe.SecretKey, c2sMatrix *hefloat.DFTMatrix) (aggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey]) {
	return p.GenAggregatedGaloisKeysNewAt(sk, c2sMatrix, 1)
}

// GenAggregatedGaloisKeysNewAt generates the aggregated hybrid keys for the CtS matrix matIdx.
func (p Parameters) GenAggregatedGaloisKeysNewAt(sk *rlwe.SecretKey, c2sMatrix *hefloat.DFTMatrix, matIdx int) (aggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey]) {

	params := p.BootstrappingParameters
	ringQ := params.RingQ()
	ringP := params.RingP()

	levelQ := params.MaxLevel()
	levelP := params.MaxLevelP()
	skQP := &rlwe.SecretKey{Point: *ring.NewPoint(params.N(), levelQ, levelP)}
	skQP.Q.CopyLvl(levelQ, &sk.Q)
	skQP.P.CopyLvl(levelP, &sk.P)
	// skQP.Q.Zero()
	// skQP.P.Zero()
	// ringQ.IMForm(sk.Q, skQP.Q)
	// ringQ.INTT(skQP.Q, skQP.Q)
	// ringP.IMForm(sk.P, skQP.P)
	// ringP.INTT(skQP.P, skQP.P)

	// Modup from q to Q
	// Q := ringQ.ModuliChain()
	// q := Q[0]
	// BRCQ := ringQ.BRedConstants()

	// var coeff, tmp, pos, neg uint64

	N := ringQ.N()

	// ModUp q->Q for ctIn[0] centered around q
	// for j := 0; j < N; j++ {

	// 	coeff = sk.Q.At(0)[j]
	// 	pos, neg = 1, 0
	// 	if coeff >= (q >> 1) {
	// 		coeff = q - coeff
	// 		pos, neg = 0, 1
	// 	}

	// 	skQP.Q.At(0)[j] = sk.Q.At(0)[j]
	// 	for i := 1; i < levelQ+1; i++ {
	// 		tmp = ring.BRedAdd(coeff, Q[i], BRCQ[i])
	// 		skQP.Q.At(i)[j] = tmp*pos + (Q[i]-tmp)*neg
	// 	}
	// }

	// ringQ.NTT(skQP.Q, skQP.Q)
	// ringQ.MForm(skQP.Q, skQP.Q)

	// if levelP >= 0 {
	// 	ringP.NTT(skQP.P, skQP.P)
	// 	ringP.MForm(skQP.P, skQP.P)
	// }

	aggregatedGaloisKeys = make(structs.Map[uint64, rlwe.GaloisKey])
	kgen := rlwe.NewKeyGenerator(params)

	// Get the first matrix from C2S
	if c2sMatrix != nil && len(c2sMatrix.Matrices) > 0 {
		secondMatrix := c2sMatrix.Matrices[matIdx]

		for rot, diagonal := range secondMatrix.Vec {
			if rot == 0 {
				continue
			}

			// perform rotate(diagonal)
			galEl := params.GaloisElement(rot)
			invGalEl := params.ModInvGaloisElement(galEl)

			// Create a new point for the rotated diagonal. Outputs stay at the top level,
			// while each ring is dropped to the level of the polynomial it reads: the
			// AutomorphismNTT loop runs over the ring level and indexes both polynomials.
			lq := diagonal.Q.Level()
			lp := levelP
			if len(diagonal.P) > 0 && diagonal.P.Level() < lp {
				lp = diagonal.P.Level()
			}
			matVec := ring.NewPoint(N, levelQ, levelP)
			ringQ.AtLevel(lq).AutomorphismNTT(diagonal.Q, invGalEl, matVec.Q)
			if lp >= 0 {
				ringP.AtLevel(lp).AutomorphismNTT(diagonal.P, invGalEl, matVec.P)
			}

			// Create Plaintext from matVec
			matVecPlaintext := &rlwe.Plaintext{Point: matVec}
			// skRotated := &rlwe.SecretKey{Point: *ring.NewPoint(N, levelQ, levelP)}
			// ringQ.AutomorphismNTT(skQP.Q, invGalEl, skRotated.Q)
			// if levelP >= 0 {
			// 	ringP.AutomorphismNTT(skQP.P, invGalEl, skRotated.P)
			// }

			evk := kgen.GenAggregatedGaloisKeys(galEl, skQP, matVecPlaintext,
				rlwe.EvaluationKeyParameters{LevelQ: &levelQ, LevelP: &levelP})
			aggregatedGaloisKeys[galEl] = evk
		}
	}
	return
}
