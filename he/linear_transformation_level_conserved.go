package he

import (
	"fmt"
	"maps"
	"slices"

	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils/structs"
)

var debugOnce = true

// EvaluateLevelConserved evaluates one linear transformation with a level-conserving
// aggregated key-switch (LCR+AKS, [56]). The rescaling by q_L is folded into the keys,
// hence neither the level nor the scale of the ciphertext changes.
//
// Reference: "Faster Bootstrapping for CKKS with Less Modulus Consumption" (IACR 2026),
// circuits/common/lintrans/lintrans_evaluator.go: MultiplyByDiagMatrixLevelConserved.
func (eval LinearTransformationEvaluator) EvaluateLevelConserved(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {
	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}
	return MultiplyByDiagMatrixLevelConserved(eval.EvaluatorForLinearTransformation, ctIn, linearTransformation, buf, lck, opOut)
}

// MultiplyByDiagMatrixLevelConserved multiplies ctIn by the plaintext matrix. The key-switch
// key holds P * rot^-1(skDense) + rot^-1(m) * skSparse / q_L, so the output of the key-switch
// is already rescaled by q_L: the level is conserved and opOut.Scale == ctIn.Scale.
func MultiplyByDiagMatrixLevelConserved(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))

	// The key folds a division by q_{LevelQ} into the key-switch and the matrix diagonal
	// carries the matching scale, so the net scale change is matrix.Scale / q_{LevelQ}.
	opOut.Scale = ctIn.Scale.Mul(matrix.Scale)
	opOut.Scale = opOut.Scale.Div(rlwe.NewScale(params.Q()[LevelQ]))
	LevelP := matrix.LevelP
	ModDownLevelP := 0

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0, ctInTmp1 := BuffCt.Q[0], BuffCt.Q[1]

	// BuffQ[0] = P * ct[0]: the rotation of the c0 part is performed on P*ct[0] so that the
	// division by q_L can be carried out exactly once on the sum.
	rQ.MulScalarBigint(ctInTmp0, rP.Modulus(), BuffQ[0])

	// Decompose ct[1] (dnum = 1) for the aggregated key-switch.
	eval.FillHoistingBuffer(LevelQ, LevelP, BuffCt.Q[1], ctIn.IsNTT, buf)

	slots := 1 << matrix.LogDimensions.Cols

	if debugOnce {
		debugOnce = false
		mk := slices.Collect(maps.Keys(lck))
		vk := slices.Collect(maps.Keys(matrix.Vec))
		slices.Sort(mk)
		slices.Sort(vk)
		fmt.Printf("[lcrdbg] slots=%d nalck=%d lckGalEl=%v vecRot=%v\n", slots, len(mk), mk, vk)
	}

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	// ct[1] part: sum_k rot_k( Decomp(ct[1]) * lck[k] ); the diagonal is embedded in the key.
	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)
		index := eval.AutomorphismIndex(galEl)

		SwitchBackDenseNoModDown(rQ, rP, galEl, buf, lck, cQP)

		if i == 0 {
			rQ.AutomorphismNTTWithIndex(cQP.Q[0], index, c0OutQP.Q)
			rQ.AutomorphismNTTWithIndex(cQP.Q[1], index, c1OutQP.Q)
			rP.AutomorphismNTTWithIndex(cQP.P[0], index, c0OutQP.P)
			rP.AutomorphismNTTWithIndex(cQP.P[1], index, c1OutQP.P)
		} else {
			rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[0], index, c0OutQP.Q)
			rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[1], index, c1OutQP.Q)
			rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[0], index, c0OutQP.P)
			rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[1], index, c1OutQP.P)
		}

		if i > 0 {
			rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
			rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
			rP.Reduce(c0OutQP.P, c0OutQP.P)
			rP.Reduce(c1OutQP.P, c1OutQP.P)
		}
	}

	rQ.ModDownNTT(rP.AtLevel(ModDownLevelP), c0OutQP.Q, c0OutQP.P, BuffQ[1], BuffP[1], c0OutQP.Q)
	rQ.ModDownNTT(rP.AtLevel(ModDownLevelP), c1OutQP.Q, c1OutQP.P, BuffQ[1], BuffP[1], c1OutQP.Q)

	// ct[0] part: sum_k rot_k(ct[0]) * m_k, then a single exact division by q_L.
	cQP.Q[1].Zero()
	for _, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)
		index := eval.AutomorphismIndex(galEl)

		pt := matrix.Vec[k]

		if galEl == 1 {
			cQP.Q[0].Copy(&BuffQ[0])
		} else {
			rQ.AutomorphismNTTWithIndex(BuffQ[0], index, cQP.Q[0])
		}

		rQ.MulCoeffsMontgomeryThenAdd(cQP.Q[0], pt.Q, cQP.Q[1])
	}

	rQ.INTT(cQP.Q[1], cQP.Q[1])

	// exact division by q_L (centered)
	rQ.DivRoundByLastModulus(cQP.Q[1], ctInTmp1)

	// Represent the coefficients modulo q_L in centered form before adding them back.
	N := rQ.N()
	Q := rQ.ModuliChain()
	BRCQ := rQ.BRedConstants()

	for j := 0; j < N; j++ {

		coeff := ctInTmp1.At(0)[j]
		pos, neg := uint64(1), uint64(0)
		if coeff >= (Q[0] >> 1) {
			coeff = Q[0] - coeff
			pos, neg = 0, 1
		}

		tmp := ring.BRedAdd(coeff, Q[LevelQ], BRCQ[LevelQ])
		ctInTmp1.At(LevelQ)[j] = tmp*pos + (Q[LevelQ]-tmp)*neg
	}

	rQ.NTT(ctInTmp1, ctInTmp1)
	rQ.Add(ctInTmp1, c0OutQP.Q, c0OutQP.Q)

	return
}
