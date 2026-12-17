package he

import (
	"fmt"
	"maps"
	"math"
	"math/big"

	// "math/big"
	"slices"

	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils/structs"
)

// EvaluatorForLinearTransformation defines a set of common and scheme agnostic method necessary to instantiate an LinearTransformationEvaluator.
type EvaluatorForLinearTransformation interface {
	rlwe.ParameterProvider
	Rescale(op1, op2 *rlwe.Ciphertext) (err error)
	GetBuffQ() [6]ring.RNSPoly
	GetBuffP() [6]ring.RNSPoly
	GetBuffCt() *rlwe.Ciphertext
	NewHoistingBuffer(LevelQ, LevelP int) rlwe.HoistingBuffer
	FillHoistingBuffer(LevelQ, LevelP int, c1 ring.RNSPoly, isNTT bool, buf rlwe.HoistingBuffer)
	CheckAndGetGaloisKey(galEl uint64) (evk *rlwe.GaloisKey, err error)
	GadgetProductLazy(LevelQ int, overwrite bool, cx ring.RNSPoly, cxIsNTT bool, gadgetCt *rlwe.GadgetCiphertext, ct *rlwe.Ciphertext) (err error)
	GadgetProductHoistedLazy(LevelQ int, overwrite bool, buf rlwe.HoistingBuffer, gadgetCt *rlwe.GadgetCiphertext, ct *rlwe.Ciphertext) (err error)
	AutomorphismHoistedLazy(LevelQ int, ctIn *rlwe.Ciphertext, buf rlwe.HoistingBuffer, galEl uint64, ctQP *rlwe.Ciphertext) (err error)
	ModDownNTT(LevelQ, LevelP int, p1Q, p1P, p2Q ring.RNSPoly)
	AutomorphismIndex(uint64) []uint64
}

type EvaluatorForDiagonalMatrix interface {
	FillHoistingBuffer(LevelQ, LevelP int, c1 ring.RNSPoly, isNTT bool, buf rlwe.HoistingBuffer)
	GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP int, ctIn *rlwe.Ciphertext, buf rlwe.HoistingBuffer, rots []int, ctPreRot map[int]*rlwe.Ciphertext) (err error)
	MultiplyByDiagMatrix(ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error)
	MultiplyByDiagMatrixBSGS(ctIn *rlwe.Ciphertext, matrix *LinearTransformation, ctInPreRot map[int]*rlwe.Ciphertext, opOut *rlwe.Ciphertext) (err error)
}

type LinearTransformationEvaluator struct {
	EvaluatorForLinearTransformation
	EvaluatorForDiagonalMatrix
}

// NewLinearTransformationEvaluator instantiates a new LinearTransformationEvaluator from a circuit.EvaluatorForLinearTransformation.
// The default hefloat.Evaluator is compliant to the EvaluatorForLinearTransformation interface.
// This method is allocation free.
func NewLinearTransformationEvaluator(eval EvaluatorForLinearTransformation) (linTransEval *LinearTransformationEvaluator) {
	return &LinearTransformationEvaluator{
		EvaluatorForLinearTransformation: eval,
		EvaluatorForDiagonalMatrix:       &defaultDiagonalMatrixEvaluator{eval},
	}
}

// defaultDiagonalMatrixEvaluator is a struct implementing the interface EvaluatorForDiagonalMatrix.
type defaultDiagonalMatrixEvaluator struct {
	EvaluatorForLinearTransformation
}

// GetPreRotatedCiphertextForDiagonalMatrixMultiplication populates ctPreRot with the pre-rotated ciphertext for the rotations rots and deletes rotated ciphertexts that are not in rots.
func (eval defaultDiagonalMatrixEvaluator) GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP int, ctIn *rlwe.Ciphertext, buf rlwe.HoistingBuffer, rots []int, ctPreRot map[int]*rlwe.Ciphertext) (err error) {
	return GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP, eval, ctIn, buf, rots, ctPreRot)
}

// MultiplyByDiagMatrix multiplies the Ciphertext "ctIn" by the plaintext matrix "matrix" and returns the result on the Ciphertext
// "opOut". Memory buffers for the decomposed ciphertext [rlwe.HoistingBuffer] must be provided.
// The naive approach is used (single hoisting and no baby-step giant-step), which is faster than MultiplyByDiagMatrixBSGS
// for matrix of only a few non-zero diagonals but uses more keys.
func (eval defaultDiagonalMatrixEvaluator) MultiplyByDiagMatrix(ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	return MultiplyByDiagMatrix(eval.EvaluatorForLinearTransformation, ctIn, matrix, buf, opOut)
}

// MultiplyByDiagMatrixBSGS multiplies the Ciphertext "ctIn" by the plaintext matrix "matrix" and returns the result on the Ciphertext "opOut".
// ctInPreRotated can be obtained with GetPreRotatedCiphertextForDiagonalMatrixMultiplication.
// The BSGS approach is used (double hoisting with baby-step giant-step), which is faster than MultiplyByDiagMatrix
// for matrix with more than a few non-zero diagonals and uses significantly less keys.
func (eval defaultDiagonalMatrixEvaluator) MultiplyByDiagMatrixBSGS(ctIn *rlwe.Ciphertext, matrix *LinearTransformation, ctPreRot map[int]*rlwe.Ciphertext, opOut *rlwe.Ciphertext) (err error) {
	return MultiplyByDiagMatrixBSGS(eval.EvaluatorForLinearTransformation, ctIn, matrix, ctPreRot, opOut)
}

// EvaluateNew takes as input a ciphertext ctIn and a linear transformation M and evaluate and returns opOut: M(ctIn).
func (eval LinearTransformationEvaluator) EvaluateNew(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer) (opOut *rlwe.Ciphertext, err error) {
	ops, err := eval.EvaluateManyNew(ctIn, []*LinearTransformation{linearTransformation}, buf)
	if err != nil {
		return nil, err
	}
	return ops[0], nil
}

// Evaluate takes as input a ciphertext ctIn, a linear transformation M and evaluates opOut: M(ctIn).
func (eval LinearTransformationEvaluator) Evaluate(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	return EvaluateLinearTransformationsMany(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, []*LinearTransformation{linearTransformation}, buf, []*rlwe.Ciphertext{opOut})
}

// Evaluate takes as input a ciphertext ctIn, a linear transformation M and evaluates opOut: M(ctIn).
func (eval LinearTransformationEvaluator) EvaluateWithTBSGS(monomials map[int]ring.Point, ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, isFirstStCOrLastCtS bool, opOut *rlwe.Ciphertext) (err error) {
	return EvaluateLinearTransformationsWithTBSGS(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, monomials, ctIn, []*LinearTransformation{linearTransformation}, buf, isFirstStCOrLastCtS, []*rlwe.Ciphertext{opOut})
}

// EvaluateManyNew takes as input a ciphertext ctIn and a list of linear transformations [M0, M1, M2, ...] and returns opOut:[M0(ctIn), M1(ctIn), M2(ctInt), ...].
func (eval LinearTransformationEvaluator) EvaluateManyNew(ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer) (opOut []*rlwe.Ciphertext, err error) {
	params := eval.GetRLWEParameters()
	opOut = make([]*rlwe.Ciphertext, len(linearTransformations))
	for i := range opOut {
		opOut[i] = rlwe.NewCiphertext(params, 1, linearTransformations[i].LevelQ, -1)
	}
	return opOut, eval.EvaluateMany(ctIn, linearTransformations, buf, opOut)
}

// EvaluateMany takes as input a ciphertext ctIn, a list of linear transformations [M0, M1, M2, ...] and a list of pre-allocated receiver opOut
// and evaluates opOut: [M0(ctIn), M1(ctIn), M2(ctIn), ...]
func (eval LinearTransformationEvaluator) EvaluateMany(ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer, opOut []*rlwe.Ciphertext) (err error) {
	return EvaluateLinearTransformationsMany(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, linearTransformations, buf, opOut)
}

// EvaluateSequentialNew takes as input a ciphertext ctIn and a list of linear transformations [M0, M1, M2, ...] and returns opOut:...M2(M1(M0(ctIn))
func (eval LinearTransformationEvaluator) EvaluateSequentialNew(ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer) (opOut *rlwe.Ciphertext, err error) {
	opOut = rlwe.NewCiphertext(eval.GetRLWEParameters(), 1, linearTransformations[0].LevelQ, -1)
	return opOut, eval.EvaluateSequential(ctIn, linearTransformations, buf, opOut)
}

// EvaluateSequential takes as input a ciphertext ctIn and a list of linear transformations [M0, M1, M2, ...] and returns opOut:...M2(M1(M0(ctIn))
func (eval LinearTransformationEvaluator) EvaluateSequential(ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	return EvaluateLinearTranformationSequential(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, linearTransformations, buf, opOut)
}

// EvaluateLinearTransformationsMany takes as input a ciphertext ctIn, a list of linear transformations [M0, M1, M2, ...] and a list of pre-allocated receiver opOut
// and evaluates opOut: [M0(ctIn), M1(ctIn), M2(ctIn), ...]
func EvaluateLinearTransformationsMany(evalLT EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer, opOut []*rlwe.Ciphertext) (err error) {

	if len(opOut) < len(linearTransformations) {
		return fmt.Errorf("output *rlwe.Ciphertext slice is too small")
	}

	for i := range linearTransformations {
		if opOut[i] == nil {
			return fmt.Errorf("output slice contains unallocated ciphertext")
		}
	}

	var LevelQ int
	LevelP := linearTransformations[0].LevelP
	for _, lt := range linearTransformations {
		LevelQ = max(LevelQ, lt.LevelQ)
		if LevelP != lt.LevelP {
			return fmt.Errorf("all [he.LinearTransformation]s must have the same LevelP")
		}
	}
	LevelQ = min(LevelQ, ctIn.Level())

	evalDiag.FillHoistingBuffer(LevelQ, LevelP, ctIn.Q[1], ctIn.IsNTT, buf)

	ctPreRot := map[int]*rlwe.Ciphertext{}

	for _, lt := range linearTransformations {
		// fmt.Println("GiantStep:", lt.GiantStep)
		if lt.GiantStep == 0 {
			return fmt.Errorf("invalid [he.LinearTransformation]: GiantStep = 0")
		} else if lt.GiantStep != -1 {
			_, _, rotN2 := lt.BSGSIndex()
			if err = evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP, ctIn, buf, rotN2, ctPreRot); err != nil {
				return fmt.Errorf("evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplication: %w", err)
			}
		}
	}

	for i, lt := range linearTransformations {
		if lt.GiantStep == -1 {
			if err = evalDiag.MultiplyByDiagMatrix(ctIn, lt, buf, opOut[i]); err != nil {
				return fmt.Errorf("evalDiag.MultiplyByDiagMatrix: %w", err)
			}
		} else {
			if err = evalDiag.MultiplyByDiagMatrixBSGS(ctIn, lt, ctPreRot, opOut[i]); err != nil {
				return fmt.Errorf("evalDiag.MultiplyByDiagMatrixBSGS: %w", err)
			}
		}
	}

	return
}

// EvaluateLinearTransformationsWithTBSGS takes as input a ciphertext ctIn, a list of linear transformations [M0, M1, M2, ...] and a list of pre-allocated receiver opOut
// and evaluates opOut: [M0(ctIn), M1(ctIn), M2(ctIn), ...]
func EvaluateLinearTransformationsWithTBSGS(evalLT EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, monomials map[int]ring.Point, ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer, isFirstStCOrLastCtS bool, opOut []*rlwe.Ciphertext) (err error) {

	if len(opOut) < len(linearTransformations) {
		return fmt.Errorf("output *rlwe.Ciphertext slice is too small")
	}

	for i := range linearTransformations {
		if opOut[i] == nil {
			return fmt.Errorf("output slice contains unallocated ciphertext")
		}
	}

	var LevelQ int
	LevelP := linearTransformations[0].LevelP
	for _, lt := range linearTransformations {
		LevelQ = max(LevelQ, lt.LevelQ)
		if LevelP != lt.LevelP {
			return fmt.Errorf("all [he.LinearTransformation]s must have the same LevelP")
		}
	}
	LevelQ = min(LevelQ, ctIn.Level())

	evalDiag.FillHoistingBuffer(LevelQ, LevelP, ctIn.Q[1], ctIn.IsNTT, buf)

	ctPreRot := map[int]*rlwe.Ciphertext{}

	// bigInts := make([]big.Int, evalLT.GetRLWEParameters().N())
	// rQ := evalLT.GetRLWEParameters().RingQAtLevel(LevelQ)
	// // rP := evalLT.GetRLWEParameters().RingPAtLevel(LevelP)
	// tmp0QP := ring.Point{Q: evalLT.GetBuffQ()[1], P: evalLT.GetBuffP()[1]}

	// ctOutQPs := make([]*rlwe.Ciphertext, len(linearTransformations))
	// fmt.Println("\n---- enter hypercube expansion ----")
	for i, lt := range linearTransformations {
		// ctOutQPs[i] = rlwe.NewCiphertext(evalLT.GetRLWEParameters(), 1, LevelQ, LevelP)

		// keys := slices.Collect(maps.Keys(lt.Vec))
		// slices.Sort(keys)
		// fmt.Println("keys:", keys)
		if lt.GiantStep != -1 && lt.BabyStep > 0 && lt.SparselyPacked {
			index, _, _, rotN3 := lt.TSBSGSIndex()
			// fmt.Println("index:", index, "rotN3:", rotN3)
			_ = index

			if err = GetPreRotatedCiphertextForDiagonalMatrixMultiplicationIncludingZero(LevelQ, LevelP, evalLT, ctIn, buf, rotN3, ctPreRot); err != nil {
				return fmt.Errorf("evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplication during tinystep: %w", err)
			}

			// rQ.INTT(ctIn.Q[0], tmp0QP.Q)
			// rQ.PolyToBigintCentered(tmp0QP.Q, 1, bigInts)
			// fmt.Println("before merging:", bigInts[:15], "rotN3:", rotN3, isFirstStCOrLastCtS)
			if err = MergePreRotatedCiphertexts(evalLT, evalDiag, monomials, ctIn, rotN3, isFirstStCOrLastCtS, buf, ctPreRot, opOut[i]); err != nil {
				return fmt.Errorf("MergePreRotatedCiphertexts during tinystep: %w", err)
			}
			// rQ.INTT(opOut[i].Q[0], tmp0QP.Q)
			// rQ.PolyToBigintCentered(tmp0QP.Q, 1, bigInts)
			// fmt.Println("after merging:", bigInts[:15])
			// rQ.INTT(opOut[i].Q[1], tmp0QP.Q)
			// rQ.PolyToBigintCentered(tmp0QP.Q, 1, bigInts)
			// fmt.Println("after merging 2:", bigInts[:15])

		}
	}

	for i, lt := range linearTransformations {
		// fmt.Println("GiantStep:", lt.GiantStep)
		if lt.GiantStep == 0 {
			return fmt.Errorf("invalid [he.LinearTransformation]: GiantStep = 0")
		} else if lt.GiantStep != -1 {
			if lt.BabyStep > 0 && lt.SparselyPacked {
				evalDiag.FillHoistingBuffer(LevelQ, LevelP, opOut[i].Q[1], opOut[i].IsNTT, buf)
				_, _, rotN2, _ := lt.TSBSGSIndex()
				delete(ctPreRot, 0)
				// fmt.Println("N2:", rotN2, "lt.giantstep:", lt.GiantStep, "lt.babystep:", lt.BabyStep)
				if err = GetPreRotatedCiphertextForDiagonalMatrixMultiplicationIncludingZero(LevelQ, LevelP, evalLT, opOut[i], buf, rotN2, ctPreRot); err != nil {
					return fmt.Errorf("evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplicationIncludingZero: %w", err)
				}
			} else {
				// panic("in hypercube expansion, babystep should be computed")
				_, _, rotN2 := lt.BSGSIndex()
				if err = evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP, ctIn, buf, rotN2, ctPreRot); err != nil {
					return fmt.Errorf("evalDiag.GetPreRotatedCiphertextForDiagonalMatrixMultiplication: %w", err)
				}
			}
		}
	}

	for i, lt := range linearTransformations {
		if lt.GiantStep == -1 {
			if err = evalDiag.MultiplyByDiagMatrix(ctIn, lt, buf, opOut[i]); err != nil {
				return fmt.Errorf("evalDiag.MultiplyByDiagMatrix: %w", err)
			}
		} else if lt.BabyStep > 0 && lt.SparselyPacked {
			if err = MultiplyByDiagMatrixTSBSGS(evalLT, opOut[i], lt, ctPreRot, isFirstStCOrLastCtS, opOut[i]); err != nil {
				return fmt.Errorf("evalDiag.MultiplyByDiagMatrixTSBSGS: %w", err)
			}
		} else {
			if err = evalDiag.MultiplyByDiagMatrixBSGS(ctIn, lt, ctPreRot, opOut[i]); err != nil {
				return fmt.Errorf("evalDiag.MultiplyByDiagMatrixBSGS: %w", err)
			}
		}
	}

	return
}

// GetPreRotatedCiphertextForDiagonalMatrixMultiplication populates ctPreRot with the pre-rotated ciphertext for the rotations rots.
func GetPreRotatedCiphertextForDiagonalMatrixMultiplication(LevelQ, LevelP int, eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, buf rlwe.HoistingBuffer, rots []int, ctPreRot map[int]*rlwe.Ciphertext) (err error) {

	params := eval.GetRLWEParameters()

	// Computes the rotation only for the ones that are not already present.
	for _, i := range rots {
		if _, ok := ctPreRot[i]; i != 0 && !ok {
			ctPreRot[i] = rlwe.NewCiphertext(params, 1, LevelQ, LevelP)
			if err = eval.AutomorphismHoistedLazy(LevelQ, ctIn, buf, params.GaloisElement(i), ctPreRot[i]); err != nil {
				return
			}
		}
	}

	return
}

// GetPreRotatedCiphertextForDiagonalMatrixMultiplication populates ctPreRot with the pre-rotated ciphertext for the rotations rots.
func GetPreRotatedCiphertextForDiagonalMatrixMultiplicationIncludingZero(LevelQ, LevelP int, eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, buf rlwe.HoistingBuffer, rots []int, ctPreRot map[int]*rlwe.Ciphertext) (err error) {

	params := eval.GetRLWEParameters()

	// Computes the rotation only for the ones that are not already present.
	for _, i := range rots {
		if _, ok := ctPreRot[i]; !ok {
			ctPreRot[i] = rlwe.NewCiphertext(params, 1, LevelQ, LevelP)
			if err = eval.AutomorphismHoistedLazy(LevelQ, ctIn, buf, params.GaloisElement(i), ctPreRot[i]); err != nil {
				return
			}
		}
	}

	return
}

// the numCoefs is the number of coefficients packed in the ciphertext
// To clean the coefficient, it will need `numCoefs - 1` switching keys by hoisting
func AdpativeSubsum(ctIn *rlwe.Ciphertext, evalLT EvaluatorForLinearTransformation, logN, subringLogN int, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	if ctIn.Degree() != 1 || opOut.Degree() != 1 {
		return fmt.Errorf("ctIn.Degree() != 1 or opOut.Degree() != 1")
	}

	params := evalLT.GetRLWEParameters()

	level := min(ctIn.Level(), opOut.Level())

	opOut.ResizeQ(level)

	*opOut.MetaData = *ctIn.MetaData

	rQ := params.RingQ().AtLevel(level)
	rP := params.RingP()

	NInv := new(big.Int).SetUint64(uint64(1 << (subringLogN - 1 - logN)))
	NInv.ModInverse(NInv, rQ.Modulus())

	// pre-multiplication by (N/n)^-1
	rQ.MulScalarBigint(ctIn.Q[0], NInv, opOut.Q[0])
	rQ.MulScalarBigint(ctIn.Q[1], NInv, opOut.Q[1])

	if !ctIn.IsNTT {
		rQ.NTT(opOut.Q[0], opOut.Q[0])
		rQ.NTT(opOut.Q[1], opOut.Q[1])
		opOut.IsNTT = true
	}

	levelP := params.RingP().Level()
	evalLT.FillHoistingBuffer(level, levelP, opOut.Q[1], opOut.IsNTT, buf)
	bufQ := evalLT.GetBuffQ()[0]
	bufQ.CopyLvl(level, &opOut.Q[0])

	indices := []int{0}

	for i := 1 << logN; i < 1<<(subringLogN-1); i += 1 << logN {
		indices = append(indices, i)
	}

	// hoisting
	ctPreRot := map[int]*rlwe.Ciphertext{}
	if err = GetPreRotatedCiphertextForDiagonalMatrixMultiplicationIncludingZero(level, levelP, evalLT, opOut, buf, indices, ctPreRot); err != nil {
		return err
	}

	cQP0 := ring.Point{Q: evalLT.GetBuffQ()[3], P: evalLT.GetBuffP()[3]}
	cQP1 := ring.Point{Q: evalLT.GetBuffQ()[4], P: evalLT.GetBuffP()[4]}
	cnt := 0
	QiOverF := params.QiOverflowMargin(level)
	PiOverF := params.PiOverflowMargin(levelP)
	for _, ct := range ctPreRot {
		if cnt == 0 {
			cQP0.Q.CopyLvl(level, &ct.Q[0])
			cQP0.P.CopyLvl(levelP, &ct.P[0])
			cQP1.Q.CopyLvl(level, &ct.Q[1])
			cQP1.P.CopyLvl(levelP, &ct.P[1])
		} else {
			rQ.AddLazy(cQP0.Q, ct.Q[0], cQP0.Q)
			rQ.AddLazy(cQP1.Q, ct.Q[1], cQP1.Q)
			rP.AddLazy(cQP0.P, ct.P[0], cQP0.P)
			rP.AddLazy(cQP1.P, ct.P[1], cQP1.P)
		}
		cnt++

		if cnt%QiOverF == QiOverF-1 {
			rQ.Reduce(cQP0.Q, cQP0.Q)
			rQ.Reduce(cQP1.Q, cQP1.Q)
		}
		if cnt%PiOverF == PiOverF-1 {
			rP.Reduce(cQP0.P, cQP0.P)
			rP.Reduce(cQP1.P, cQP1.P)
		}
	}

	if cnt%QiOverF != 0 {
		rQ.Reduce(cQP0.Q, cQP0.Q)
		rQ.Reduce(cQP1.Q, cQP1.Q)
	}
	if cnt%PiOverF != 0 {
		rP.Reduce(cQP0.P, cQP0.P)
		rP.Reduce(cQP1.P, cQP1.P)
	}

	evalLT.ModDownNTT(level, levelP, cQP0.Q, cQP0.P, opOut.Q[0])
	evalLT.ModDownNTT(level, levelP, cQP1.Q, cQP1.P, opOut.Q[1])

	return
}

// EvaluateLinearTranformationSequential takes as input a ciphertext ctIn and a list of linear transformations [M0, M1, M2, ...] and evaluates opOut:...M2(M1(M0(ctIn))
func EvaluateLinearTranformationSequential(evalLT EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, ctIn *rlwe.Ciphertext, linearTransformations []*LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	if err = EvaluateLinearTransformationsMany(evalLT, evalDiag, ctIn, linearTransformations[:1], buf, []*rlwe.Ciphertext{opOut}); err != nil {
		return fmt.Errorf("EvaluateLinearTransformationsMany: %w", err)
	}

	for i := 1; i < len(linearTransformations); i++ {

		if err = evalLT.Rescale(opOut, opOut); err != nil {
			return fmt.Errorf("evalLT.Rescale: %w", err)
		}

		if err = EvaluateLinearTransformationsMany(evalLT, evalDiag, opOut, linearTransformations[i:i+1], buf, []*rlwe.Ciphertext{opOut}); err != nil {
			return fmt.Errorf("EvaluateLinearTransformationsMany: %w", err)
		}
	}

	return
}

// MultiplyByDiagMatrix multiplies the Ciphertext "ctIn" by the plaintext matrix "matrix" and returns the result on the Ciphertext
// "opOut". Memory buffers for the decomposed ciphertext BuffDecompQP, BuffDecompQP must be provided, those are list of poly of ringQ and ringP
// respectively, each of size params.Beta().
// The naive approach is used (single hoisting and no baby-step giant-step), which is faster than MultiplyByDiagMatrixBSGS
// for matrix of only a few non-zero diagonals but uses more keys.
func MultiplyByDiagMatrix(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	QiOverF := params.QiOverflowMargin(LevelQ)
	PiOverF := params.PiOverflowMargin(LevelP)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	ct0TimesP := BuffQ[0] // ct0 * P mod Q
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0, ctInTmp1 := BuffCt.Q[0], BuffCt.Q[1]

	rQ.MulScalarBigint(ctInTmp0, rP.Modulus(), ct0TimesP) // P*c0

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	var state bool
	if keys[0] == 0 {
		state = true
		keys = keys[1:]
	}

	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)

		var evk *rlwe.GaloisKey
		var err error
		if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
			return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		}

		if evk.LevelP() != LevelP {
			return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		}

		index := eval.AutomorphismIndex(galEl)

		if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
			return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
		}

		rQ.Add(cQP.Q[0], ct0TimesP, cQP.Q[0])

		rQ.AutomorphismNTTWithIndex(cQP.Q[0], index, tmp0QP.Q)
		rQ.AutomorphismNTTWithIndex(cQP.Q[1], index, tmp1QP.Q)
		rP.AutomorphismNTTWithIndex(cQP.P[0], index, tmp0QP.P)
		rP.AutomorphismNTTWithIndex(cQP.P[1], index, tmp1QP.P)

		pt := matrix.Vec[k]

		if i == 0 {
			// keyswitch(c1_Q) = (d0_QP, d1_QP)
			rQ.MulCoeffsMontgomery(pt.Q, tmp0QP.Q, c0OutQP.Q)
			rQ.MulCoeffsMontgomery(pt.Q, tmp1QP.Q, c1OutQP.Q)
			rP.MulCoeffsMontgomery(pt.P, tmp0QP.P, c0OutQP.P)
			rP.MulCoeffsMontgomery(pt.P, tmp1QP.P, c1OutQP.P)
		} else {
			// keyswitch(c1_Q) = (d0_QP, d1_QP)
			rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp0QP.Q, c0OutQP.Q)
			rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp1QP.Q, c1OutQP.Q)
			rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp0QP.P, c0OutQP.P)
			rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp1QP.P, c1OutQP.P)
		}

		if i%QiOverF == QiOverF-1 {
			rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
			rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
		}

		if i%PiOverF == PiOverF-1 {
			rP.Reduce(c0OutQP.P, c0OutQP.P)
			rP.Reduce(c1OutQP.P, c1OutQP.P)
		}
	}

	if len(keys)%QiOverF == 0 {
		rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
		rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
	}

	if len(keys)%PiOverF == 0 {
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	eval.ModDownNTT(LevelQ, LevelP, c0OutQP.Q, c0OutQP.P, c0OutQP.Q) // sum(phi(c0 * P + d0_QP))/P
	eval.ModDownNTT(LevelQ, LevelP, c1OutQP.Q, c1OutQP.P, c1OutQP.Q) // sum(phi(d1_QP))/P

	if state { // Rotation by zero
		rQ.MulCoeffsMontgomeryThenAdd(matrix.Vec[0].Q, ctInTmp0, c0OutQP.Q) // opOut += c0_Q * plaintext
		rQ.MulCoeffsMontgomeryThenAdd(matrix.Vec[0].Q, ctInTmp1, c1OutQP.Q) // opOut += c1_Q * plaintext
	}

	return
}

// MultiplyByDiagMatrixBSGS multiplies the Ciphertext "ctIn" by the plaintext matrix "matrix" and returns the result on the Ciphertext "opOut".
// ctInPreRotated can be obtained with GetPreRotatedCiphertextForDiagonalMatrixMultiplication.
// The BSGS approach is used (double hoisting with baby-step giant-step), which is faster than MultiplyByDiagMatrix
// for matrix with more than a few non-zero diagonals and uses significantly less keys.
func MultiplyByDiagMatrixBSGS(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, ctInPreRot map[int]*rlwe.Ciphertext, opOut *rlwe.Ciphertext) (err error) {

	params := eval.GetRLWEParameters()

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()

	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	QiOverF := params.QiOverflowMargin(LevelQ) >> 1
	PiOverF := params.PiOverflowMargin(LevelP) >> 1

	// Computes the N2 rotations indexes of the non-zero rows of the diagonalized DFT matrix for the baby-step giant-step algorithm
	index, _, _ := matrix.BSGSIndex()
	// fmt.Println("index for BSGS:", index)
	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0, ctInTmp1 := BuffCt.Q[0], BuffCt.Q[1]

	// Accumulator inner loop
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	// Accumulator outer loop
	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	// Result in QP
	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	P := rP.Modulus()

	rQ.MulScalarBigint(ctInTmp0, P, ctInTmp0) // P*c0
	rQ.MulScalarBigint(ctInTmp1, P, ctInTmp1) // P*c1

	keys := slices.Collect(maps.Keys(index))
	slices.Sort(keys)

	// OUTER LOOP
	var cnt0 int
	for _, j := range keys {

		// INNER LOOP
		var cnt1 int
		for _, i := range index[j] {

			pt := matrix.Vec[j+i]
			ct := ctInPreRot[i]

			if i == 0 {
				if cnt1 == 0 {
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ctInTmp0, tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ctInTmp1, tmp1QP.Q)
					tmp0QP.P.Zero()
					tmp1QP.P.Zero()
				} else {
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ctInTmp0, tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ctInTmp1, tmp1QP.Q)
				}
			} else {
				if cnt1 == 0 {
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ct.Q[0], tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ct.Q[1], tmp1QP.Q)
					rP.MulCoeffsMontgomeryLazy(pt.P, ct.P[0], tmp0QP.P)
					rP.MulCoeffsMontgomeryLazy(pt.P, ct.P[1], tmp1QP.P)
				} else {
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ct.Q[0], tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ct.Q[1], tmp1QP.Q)
					rP.MulCoeffsMontgomeryLazyThenAddLazy(pt.P, ct.P[0], tmp0QP.P)
					rP.MulCoeffsMontgomeryLazyThenAddLazy(pt.P, ct.P[1], tmp1QP.P)
				}
			}

			if cnt1%QiOverF == QiOverF-1 {
				rQ.Reduce(tmp0QP.Q, tmp0QP.Q)
				rQ.Reduce(tmp1QP.Q, tmp1QP.Q)
			}

			if cnt1%PiOverF == PiOverF-1 {
				rP.Reduce(tmp0QP.P, tmp0QP.P)
				rP.Reduce(tmp1QP.P, tmp1QP.P)
			}

			cnt1++
		}

		if cnt1%QiOverF != 0 {
			rQ.Reduce(tmp0QP.Q, tmp0QP.Q)
			rQ.Reduce(tmp1QP.Q, tmp1QP.Q)
		}

		if cnt1%PiOverF != 0 {
			rP.Reduce(tmp0QP.P, tmp0QP.P)
			rP.Reduce(tmp1QP.P, tmp1QP.P)
		}

		// If j != 0, then rotates ((tmp0QP.Q, tmp0QP.P), (tmp1QP.Q, tmp1QP.P)) by N1*j and adds the result on ((cQP.Value[0].Q, cQP.Value[0].P), (cQP.Value[1].Q, cQP.Value[1].P))
		if j != 0 {

			// Hoisting of the ModDown of sum(sum(phi(d1) * plaintext))
			eval.ModDownNTT(LevelQ, LevelP, tmp1QP.Q, tmp1QP.P, tmp1QP.Q) // c1 * plaintext + sum(phi(d1) * plaintext) + phi(c1) * plaintext mod Q

			galEl := params.GaloisElement(j)

			var evk *rlwe.GaloisKey
			var err error
			if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
				return fmt.Errorf("CheckAndGetGaloisKey: %w", err)
			}

			if evk.LevelP() != LevelP {
				return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
			}

			rotIndex := eval.AutomorphismIndex(galEl)
			// EvaluationKey(P*phi(tmpRes_1)) = (d0, d1) in base QP
			if err = eval.GadgetProductLazy(LevelQ, true, tmp1QP.Q, true, &evk.GadgetCiphertext, cQP); err != nil {
				return fmt.Errorf("eval.GadgetProductLazy: %w", err)
			}

			rQ.Add(cQP.Q[0], tmp0QP.Q, cQP.Q[0])
			rP.Add(cQP.P[0], tmp0QP.P, cQP.P[0])

			// Outer loop rotations
			if cnt0 == 0 {
				rQ.AutomorphismNTTWithIndex(cQP.Q[0], rotIndex, c0OutQP.Q)
				rQ.AutomorphismNTTWithIndex(cQP.Q[1], rotIndex, c1OutQP.Q)
				rP.AutomorphismNTTWithIndex(cQP.P[0], rotIndex, c0OutQP.P)
				rP.AutomorphismNTTWithIndex(cQP.P[1], rotIndex, c1OutQP.P)
			} else {
				rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[0], rotIndex, c0OutQP.Q)
				rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[1], rotIndex, c1OutQP.Q)
				rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[0], rotIndex, c0OutQP.P)
				rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[1], rotIndex, c1OutQP.P)
			}

			// Else directly adds on ((cQP.Value[0].Q, cQP.Value[0].P), (cQP.Value[1].Q, cQP.Value[1].P))
		} else {
			if cnt0 == 0 {
				c0OutQP.Q.CopyLvl(LevelQ, &tmp0QP.Q)
				c0OutQP.P.CopyLvl(LevelP, &tmp0QP.P)
				c1OutQP.Q.CopyLvl(LevelQ, &tmp1QP.Q)
				c1OutQP.P.CopyLvl(LevelP, &tmp1QP.P)
			} else {
				rQ.AddLazy(c0OutQP.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.AddLazy(c1OutQP.Q, tmp1QP.Q, c1OutQP.Q)
				rP.AddLazy(c0OutQP.P, tmp0QP.P, c0OutQP.P)
				rP.AddLazy(c1OutQP.P, tmp1QP.P, c1OutQP.P)
			}
		}

		if cnt0%QiOverF == QiOverF-1 {
			rQ.Reduce(opOut.Q[0], opOut.Q[0])
			rQ.Reduce(opOut.Q[1], opOut.Q[1])
		}

		if cnt0%PiOverF == PiOverF-1 {
			rP.Reduce(c0OutQP.P, c0OutQP.P)
			rP.Reduce(c1OutQP.P, c1OutQP.P)
		}

		cnt0++
	}

	if cnt0%QiOverF != 0 {
		rQ.Reduce(opOut.Q[0], opOut.Q[0])
		rQ.Reduce(opOut.Q[1], opOut.Q[1])
	}

	if cnt0%PiOverF != 0 {
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	eval.ModDownNTT(LevelQ, LevelP, opOut.Q[0], c0OutQP.P, opOut.Q[0]) // sum(phi(c0 * P + d0_QP))/P
	eval.ModDownNTT(LevelQ, LevelP, opOut.Q[1], c1OutQP.P, opOut.Q[1]) // sum(phi(d1_QP))/P

	return
}

func MultiplyByDiagMatrixTSBSGS(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, ctInPreRot map[int]*rlwe.Ciphertext, isFirstStCOrLastCtS bool, opOut *rlwe.Ciphertext) (err error) {

	params := eval.GetRLWEParameters()

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()

	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	QiOverF := params.QiOverflowMargin(LevelQ) >> 1
	PiOverF := params.PiOverflowMargin(LevelP) >> 1

	// Computes the N2 rotations indexes of the non-zero rows of the diagonalized DFT matrix for the baby-step giant-step algorithm
	index, rotN1, rotN2, rotN3 := matrix.TSBSGSIndex()
	_ = rotN1
	_ = rotN2
	_ = rotN3

	// fmt.Println("index:", index)

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0, ctInTmp1 := BuffCt.Q[0], BuffCt.Q[1]

	// Accumulator inner loop
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}
	// tmpPt := ring.Point{Q: BuffQ[0], P: BuffP[0]}
	// _ = tmpPt

	// Accumulator outer loop
	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	// Result in QP
	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	P := rP.Modulus()

	rQ.MulScalarBigint(ctInTmp0, P, ctInTmp0) // P*c0
	rQ.MulScalarBigint(ctInTmp1, P, ctInTmp1) // P*c1

	keys := slices.Collect(maps.Keys(index))
	slices.Sort(keys)

	// OUTER LOOP
	var cnt0 int
	for _, j := range keys { // gs

		// INNER LOOP
		var cnt1 int
		for i := range index[j] {
			pt := matrix.PackedVec[i+j]

			ct := ctInPreRot[i]

			if i == 0 {
				if cnt1 == 0 {
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ctInTmp0, tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ctInTmp1, tmp1QP.Q)
					tmp0QP.P.Zero()
					tmp1QP.P.Zero()
				} else {
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ctInTmp0, tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ctInTmp1, tmp1QP.Q)
				}
			} else {
				if cnt1 == 0 {
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ct.Q[0], tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazy(pt.Q, ct.Q[1], tmp1QP.Q)
					rP.MulCoeffsMontgomeryLazy(pt.P, ct.P[0], tmp0QP.P)
					rP.MulCoeffsMontgomeryLazy(pt.P, ct.P[1], tmp1QP.P)
				} else {
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ct.Q[0], tmp0QP.Q)
					rQ.MulCoeffsMontgomeryLazyThenAddLazy(pt.Q, ct.Q[1], tmp1QP.Q)
					rP.MulCoeffsMontgomeryLazyThenAddLazy(pt.P, ct.P[0], tmp0QP.P)
					rP.MulCoeffsMontgomeryLazyThenAddLazy(pt.P, ct.P[1], tmp1QP.P)
				}
			}

			if cnt1%QiOverF == QiOverF-1 {
				rQ.Reduce(tmp0QP.Q, tmp0QP.Q)
				rQ.Reduce(tmp1QP.Q, tmp1QP.Q)
			}

			if cnt1%PiOverF == PiOverF-1 {
				rP.Reduce(tmp0QP.P, tmp0QP.P)
				rP.Reduce(tmp1QP.P, tmp1QP.P)
			}

			cnt1++

		}

		if cnt1%QiOverF != 0 {
			rQ.Reduce(tmp0QP.Q, tmp0QP.Q)
			rQ.Reduce(tmp1QP.Q, tmp1QP.Q)
		}

		if cnt1%PiOverF != 0 {
			rP.Reduce(tmp0QP.P, tmp0QP.P)
			rP.Reduce(tmp1QP.P, tmp1QP.P)
		}

		// If j != 0, then rotates ((tmp0QP.Q, tmp0QP.P), (tmp1QP.Q, tmp1QP.P)) by N1*j and adds the result on ((cQP.Value[0].Q, cQP.Value[0].P), (cQP.Value[1].Q, cQP.Value[1].P))
		if j != 0 {
			// Hoisting of the ModDown of sum(sum(phi(d1) * plaintext))
			eval.ModDownNTT(LevelQ, LevelP, tmp1QP.Q, tmp1QP.P, tmp1QP.Q) // c1 * plaintext + sum(phi(d1) * plaintext) + phi(c1) * plaintext mod Q

			galEl := params.GaloisElement(j)

			var evk *rlwe.GaloisKey
			var err error
			if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
				return fmt.Errorf("CheckAndGetGaloisKey: %w", err)
			}

			if evk.LevelP() != LevelP {
				return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
			}

			rotIndex := eval.AutomorphismIndex(galEl)
			// EvaluationKey(P*phi(tmpRes_1)) = (d0, d1) in base QP
			if err = eval.GadgetProductLazy(LevelQ, true, tmp1QP.Q, true, &evk.GadgetCiphertext, cQP); err != nil {
				return fmt.Errorf("eval.GadgetProductLazy: %w", err)
			}

			rQ.Add(cQP.Q[0], tmp0QP.Q, cQP.Q[0])
			rP.Add(cQP.P[0], tmp0QP.P, cQP.P[0])

			// Outer loop rotations
			if cnt0 == 0 {
				rQ.AutomorphismNTTWithIndex(cQP.Q[0], rotIndex, c0OutQP.Q)
				rQ.AutomorphismNTTWithIndex(cQP.Q[1], rotIndex, c1OutQP.Q)
				rP.AutomorphismNTTWithIndex(cQP.P[0], rotIndex, c0OutQP.P)
				rP.AutomorphismNTTWithIndex(cQP.P[1], rotIndex, c1OutQP.P)
			} else {
				rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[0], rotIndex, c0OutQP.Q)
				rQ.AutomorphismNTTWithIndexThenAddLazy(cQP.Q[1], rotIndex, c1OutQP.Q)
				rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[0], rotIndex, c0OutQP.P)
				rP.AutomorphismNTTWithIndexThenAddLazy(cQP.P[1], rotIndex, c1OutQP.P)
			}

			// Else directly adds on ((cQP.Value[0].Q, cQP.Value[0].P), (cQP.Value[1].Q, cQP.Value[1].P))
		} else {
			if cnt0 == 0 {
				c0OutQP.Q.CopyLvl(LevelQ, &tmp0QP.Q)
				c0OutQP.P.CopyLvl(LevelP, &tmp0QP.P)
				c1OutQP.Q.CopyLvl(LevelQ, &tmp1QP.Q)
				c1OutQP.P.CopyLvl(LevelP, &tmp1QP.P)
			} else {
				rQ.AddLazy(c0OutQP.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.AddLazy(c1OutQP.Q, tmp1QP.Q, c1OutQP.Q)
				rP.AddLazy(c0OutQP.P, tmp0QP.P, c0OutQP.P)
				rP.AddLazy(c1OutQP.P, tmp1QP.P, c1OutQP.P)
			}
		}

		if cnt0%QiOverF == QiOverF-1 {
			rQ.Reduce(opOut.Q[0], opOut.Q[0])
			rQ.Reduce(opOut.Q[1], opOut.Q[1])
		}

		if cnt0%PiOverF == PiOverF-1 {
			rP.Reduce(c0OutQP.P, c0OutQP.P)
			rP.Reduce(c1OutQP.P, c1OutQP.P)
		}

		cnt0++
	}

	if cnt0%QiOverF != 0 {
		rQ.Reduce(opOut.Q[0], opOut.Q[0])
		rQ.Reduce(opOut.Q[1], opOut.Q[1])
	}

	if cnt0%PiOverF != 0 {
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	eval.ModDownNTT(LevelQ, LevelP, opOut.Q[0], c0OutQP.P, opOut.Q[0]) // sum(phi(c0 * P + d0_QP))/P
	eval.ModDownNTT(LevelQ, LevelP, opOut.Q[1], c1OutQP.P, opOut.Q[1]) // sum(phi(d1_QP))/P

	return
}

// EvaluateCompactAKS evaluates a linear transformation with CompactAKS rescaling.
// This function uses aggregated key-switching keys that embed the rescaling operation,
// allowing the level to be conserved after the linear transformation.
// The structure resembles EvaluateLinearTransformationsMany, but only the first (and only)
// transformation uses CompactAKS technique (no rescaling needed).
func (eval LinearTransformationEvaluator) EvaluateCompactAKS(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {
	// fmt.Println("EvaluateCompactAKS")
	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}

	levelP := linearTransformation.LevelP
	if levelP != linearTransformation.LevelP {
		return fmt.Errorf("all linearTransformations must have the same levelP")
	}

	// Evaluate with CompactAKS technique (no rescaling)
	if err = MultiplyByDiagMatrixCompactAKS(eval.EvaluatorForLinearTransformation, ctIn, linearTransformation, buf, lck, opOut); err != nil {
		return fmt.Errorf("MultiplyByDiagMatrixCompactAKS: %w", err)
	}

	// No need to rescale now - CompactAKS conserves the level
	return
}

func (eval LinearTransformationEvaluator) EvaluateGHS(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {
	// fmt.Println("EvaluateCompactAKS")
	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}

	levelP := linearTransformation.LevelP
	if levelP != linearTransformation.LevelP {
		return fmt.Errorf("all linearTransformations must have the same levelP")
	}

	// Evaluate with CompactAKS technique (no rescaling)
	if err = MultiplyByDiagMatrixGHS(eval.EvaluatorForLinearTransformation, ctIn, linearTransformation, buf, lck, opOut); err != nil {
		return fmt.Errorf("MultiplyByDiagMatrixCompactAKS: %w", err)
	}

	return
}

func (eval LinearTransformationEvaluator) EvaluateRescaleMatrixFirst(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	// fmt.Println("EvaluateCompactAKS")
	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}

	levelP := linearTransformation.LevelP
	if levelP != linearTransformation.LevelP {
		return fmt.Errorf("all linearTransformations must have the same levelP")
	}

	// Evaluate with rescaling first technique
	zV := rlwe.NewCiphertext(eval.GetRLWEParameters(), opOut.Degree(), opOut.Level(), 0)
	if err = MultiplyByDiagMatrixRescaleFirst(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, linearTransformation, buf, zV); err != nil {
		return fmt.Errorf("MultiplyByDiagMatrixRescaleFirst: %w", err)
	}
	opOut.Copy(zV)

	return
}

func (eval LinearTransformationEvaluator) EvaluateAggregatedHybridKeySwitching(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, EvkAggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey], opOut *rlwe.Ciphertext) (err error) {
	// fmt.Println("EvaluateCompactAKS")
	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}

	levelP := linearTransformation.LevelP
	if levelP != linearTransformation.LevelP {
		return fmt.Errorf("all linearTransformations must have the same levelP")
	}

	// fmt.Println("before rescale level:", ctIn.Level())
	// Evaluate with rescaling first technique
	zV := rlwe.NewCiphertext(eval.GetRLWEParameters(), opOut.Degree(), opOut.Level(), 0)
	if err = MultiplyByDiagMatrixAggregatedHybridKeySwitching(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, linearTransformation, buf, EvkAggregatedGaloisKeys, zV); err != nil {
		return fmt.Errorf("MultiplyByDiagMatrixRescaleFirst: %w", err)
	}
	opOut.Copy(zV)
	// fmt.Println("after rescale level:", opOut.Level())

	return
}

func SwitchBackDense(ringQ, ringP ring.RNSRing, galEl uint64, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) {
	lck0 := lck[galEl]

	levelP := (*lck0)[0].LevelP()

	ringQ.MulCoeffsMontgomery(buf[0].Q, (*lck0)[1].Q, buf[1].Q)
	ringP.AtLevel(levelP).MulCoeffsMontgomery(buf[0].P, (*lck0)[1].P, buf[1].P)
	ringQ.MulCoeffsMontgomery(buf[0].Q, (*lck0)[0].Q, buf[2].Q)
	ringP.AtLevel(levelP).MulCoeffsMontgomery(buf[0].P, (*lck0)[0].P, buf[2].P)

	ringQ.ModDownNTT(ringP.AtLevel(levelP), buf[2].Q, buf[2].P, buf[3].Q, buf[3].P, opOut.Q[0])
	ringQ.ModDownNTT(ringP.AtLevel(levelP), buf[1].Q, buf[1].P, buf[3].Q, buf[3].P, opOut.Q[1])
}

func SwitchBackDenseNoModDown(ringQ, ringP ring.RNSRing, galEl uint64, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) {
	lck0 := lck[galEl]

	// fmt.Println("former several values (should equal)", (*lck0)[0].Q.At(0)[:10]) // P * sk_sparse
	levelP := (*lck0)[0].LevelP()

	ringQ.MulCoeffsMontgomery(buf[0].Q, (*lck0)[1].Q, opOut.Q[1])
	ringP.AtLevel(levelP).MulCoeffsMontgomery(buf[0].P, (*lck0)[1].P, opOut.P[1])
	ringQ.MulCoeffsMontgomery(buf[0].Q, (*lck0)[0].Q, opOut.Q[0])
	ringP.AtLevel(levelP).MulCoeffsMontgomery(buf[0].P, (*lck0)[0].P, opOut.P[0])
}

// MultiplyByDiagMatrixCompactAKS multiplies the Ciphertext ctIn by the plaintext matrix and returns the result on the Ciphertext
// opOut. Only buf[0] is used from the hoisting buffer. `lck` stands for CompactAKS keys.
// This implements GHS-style CompactAKS aggregated key-switching where the level is conserved after linear transformation.
func MultiplyByDiagMatrixCompactAKS(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	// opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP
	ModDownLevelP := 0

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	// QiOverF := params.QiOverflowMargin(LevelQ)
	// PiOverF := params.PiOverflowMargin(LevelP)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	ct0TimesP := BuffQ[0] // ct0 * P mod Q
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0 := BuffCt.Q[0]

	rQ.MulScalarBigint(ctInTmp0, rP.AtLevel(ModDownLevelP).Modulus(), ct0TimesP) // P*c0

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	// a part
	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)

		var evk *rlwe.GaloisKey
		var err error
		if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
			return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		}

		if evk.LevelP() != LevelP {
			return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		}

		index := eval.AutomorphismIndex(galEl)

		// if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
		// 	return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
		// }
		SwitchBackDenseNoModDown(rQ, rP, galEl, buf, lck, cQP)

		pt := matrix.Vec[k]
		// fmt.Println("pt:", pt.Q[0][:5])
		if false {

			rQ.Add(cQP.Q[0], ct0TimesP, cQP.Q[0])

			rQ.AutomorphismNTTWithIndex(cQP.Q[0], index, tmp0QP.Q)
			rQ.AutomorphismNTTWithIndex(cQP.Q[1], index, tmp1QP.Q)
			rP.AutomorphismNTTWithIndex(cQP.P[0], index, tmp0QP.P)
			rP.AutomorphismNTTWithIndex(cQP.P[1], index, tmp1QP.P)

			if i == 0 {
				// keyswitch(c1_Q) = (d0_QP, d1_QP)
				rQ.MulCoeffsMontgomery(pt.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.MulCoeffsMontgomery(pt.Q, tmp1QP.Q, c1OutQP.Q)
				rP.MulCoeffsMontgomery(pt.P, tmp0QP.P, c0OutQP.P)
				rP.MulCoeffsMontgomery(pt.P, tmp1QP.P, c1OutQP.P)
			} else {
				// keyswitch(c1_Q) = (d0_QP, d1_QP)
				rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp1QP.Q, c1OutQP.Q)
				rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp0QP.P, c0OutQP.P)
				rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp1QP.P, c1OutQP.P)
			}

		} else {
			// rQ.AutomorphismNTTWithIndex(cQP.Q[0], index, tmp0QP.Q)
			// rQ.AutomorphismNTTWithIndex(cQP.Q[1], index, tmp1QP.Q)
			// rP.AutomorphismNTTWithIndex(cQP.P[0], index, tmp0QP.P)
			// rP.AutomorphismNTTWithIndex(cQP.P[1], index, tmp1QP.P)

			// if i == 0 {
			// 	// keyswitch(c1_Q) = (d0_QP, d1_QP)
			// 	rQ.MulCoeffsMontgomery(pt.Q, tmp0QP.Q, c0OutQP.Q)
			// 	rQ.MulCoeffsMontgomery(pt.Q, tmp1QP.Q, c1OutQP.Q)
			// 	rP.MulCoeffsMontgomery(pt.P, tmp0QP.P, c0OutQP.P)
			// 	rP.MulCoeffsMontgomery(pt.P, tmp1QP.P, c1OutQP.P)
			// } else {
			// 	// keyswitch(c1_Q) = (d0_QP, d1_QP)
			// 	rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp0QP.Q, c0OutQP.Q)
			// 	rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp1QP.Q, c1OutQP.Q)
			// 	rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp0QP.P, c0OutQP.P)
			// 	rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp1QP.P, c1OutQP.P)
			// }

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

			// rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
			// rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
			// rP.Reduce(c0OutQP.P, c0OutQP.P)
			// rP.Reduce(c1OutQP.P, c1OutQP.P)

			rQ.AutomorphismNTTWithIndex(ct0TimesP, index, cQP.Q[0])
			rQ.MulCoeffsMontgomeryThenAdd(pt.Q, cQP.Q[0], c0OutQP.Q)

		}

		rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
		rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	rQ.INTTLazy(c0OutQP.Q, c0OutQP.Q)
	rQ.INTTLazy(c1OutQP.Q, c1OutQP.Q)
	rP.AtLevel(ModDownLevelP).INTTLazy(c0OutQP.P, c0OutQP.P)
	rP.AtLevel(ModDownLevelP).INTTLazy(c1OutQP.P, c1OutQP.P)

	rQ.ModDown(rP.AtLevel(ModDownLevelP), c0OutQP.Q, c0OutQP.P, BuffQ[0], BuffP[0], c0OutQP.Q)
	rQ.ModDown(rP.AtLevel(ModDownLevelP), c1OutQP.Q, c1OutQP.P, BuffQ[0], BuffP[0], c1OutQP.Q)
	rQ.DivRoundByLastModulus(c0OutQP.Q, c0OutQP.Q)
	rQ.DivRoundByLastModulus(c1OutQP.Q, c1OutQP.Q)

	rQ.AtLevel(LevelQ-1).NTT(c0OutQP.Q, c0OutQP.Q)
	rQ.AtLevel(LevelQ-1).NTT(c1OutQP.Q, c1OutQP.Q)

	opOut.ResizeQ(LevelQ - 1)

	// eval.ModDownNTT(LevelQ, LevelP-1, c0OutQP.Q, c0OutQP.P, c0OutQP.Q) // sum(phi(c0 * P + d0_QP))/P
	// eval.ModDownNTT(LevelQ, LevelP-1, c1OutQP.Q, c1OutQP.P, c1OutQP.Q) // sum(phi(d1_QP))/P
	return
}

// MultiplyByDiagMatrixGHS multiplies the Ciphertext ctIn by the plaintext matrix and returns the result on the Ciphertext
// opOut. Only buf[0] is used from the hoisting buffer. `lck` stands for CompactAKS keys.
// This implements GHS-style CompactAKS aggregated key-switching where the level is conserved after linear transformation.
func MultiplyByDiagMatrixGHS(eval EvaluatorForLinearTransformation, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, lck structs.Map[uint64, rlwe.VectorQP], opOut *rlwe.Ciphertext) (err error) {

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	// opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP
	ModDownLevelP := 1

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	// QiOverF := params.QiOverflowMargin(LevelQ)
	// PiOverF := params.PiOverflowMargin(LevelP)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	ct0TimesP := BuffQ[0] // ct0 * P mod Q
	ct0TimesPModP := BuffP[0]
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	ctInTmp0 := BuffCt.Q[0]

	// rQ.MulScalarBigint(ctInTmp0, rP.AtLevel(ModDownLevelP).Modulus(), ct0TimesP) // P*c0
	ct0TimesP.Copy(&ctInTmp0)
	ct0TimesPModP.Copy(&buf[1].P)
	// rQ.INTT(ct0TimesP, ct0TimesP)
	// rQ.ModUp(rP.AtLevel(ModDownLevelP), ct0TimesP, cQP.Q[0], ct0TimesPModP)
	// rP.AtLevel(ModDownLevelP).NTT(ct0TimesPModP, ct0TimesPModP)
	// rQ.NTT(ct0TimesP, ct0TimesP)

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	// a part
	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)

		// var evk *rlwe.GaloisKey
		// var err error
		// if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
		// 	return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		// }

		// if evk.LevelP() != LevelP {
		// 	return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		// }

		index := eval.AutomorphismIndex(galEl)

		// if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
		// 	return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
		// }
		SwitchBackDenseNoModDown(rQ, rP, galEl, buf, lck, cQP)

		pt := matrix.Vec[k]
		// fmt.Println("pt:", pt.Q[0][:5])
		if false {

			rQ.Add(cQP.Q[0], ct0TimesP, cQP.Q[0])

			rQ.AutomorphismNTTWithIndex(cQP.Q[0], index, tmp0QP.Q)
			rQ.AutomorphismNTTWithIndex(cQP.Q[1], index, tmp1QP.Q)
			rP.AutomorphismNTTWithIndex(cQP.P[0], index, tmp0QP.P)
			rP.AutomorphismNTTWithIndex(cQP.P[1], index, tmp1QP.P)

			if i == 0 {
				// keyswitch(c1_Q) = (d0_QP, d1_QP)
				rQ.MulCoeffsMontgomery(pt.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.MulCoeffsMontgomery(pt.Q, tmp1QP.Q, c1OutQP.Q)
				rP.MulCoeffsMontgomery(pt.P, tmp0QP.P, c0OutQP.P)
				rP.MulCoeffsMontgomery(pt.P, tmp1QP.P, c1OutQP.P)
			} else {
				// keyswitch(c1_Q) = (d0_QP, d1_QP)
				rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp0QP.Q, c0OutQP.Q)
				rQ.MulCoeffsMontgomeryThenAdd(pt.Q, tmp1QP.Q, c1OutQP.Q)
				rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp0QP.P, c0OutQP.P)
				rP.MulCoeffsMontgomeryThenAdd(pt.P, tmp1QP.P, c1OutQP.P)
			}

		} else {
			// keyswitch(c1, ksk containing pt)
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

			// rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
			// rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
			// rP.Reduce(c0OutQP.P, c0OutQP.P)
			// rP.Reduce(c1OutQP.P, c1OutQP.P)

			// rot(c0) * pt
			rQ.AutomorphismNTTWithIndex(ct0TimesP, index, cQP.Q[0])
			rP.AutomorphismNTTWithIndex(ct0TimesPModP, index, cQP.P[0])
			rQ.MulCoeffsMontgomeryThenAdd(pt.Q, cQP.Q[0], c0OutQP.Q)
			rP.MulCoeffsMontgomeryThenAdd(pt.P, cQP.P[0], c0OutQP.P)

			rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
			rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
			rP.Reduce(c0OutQP.P, c0OutQP.P)
			rP.Reduce(c1OutQP.P, c1OutQP.P)
		}

	}

	rQ.INTTLazy(c0OutQP.Q, c0OutQP.Q)
	rQ.INTTLazy(c1OutQP.Q, c1OutQP.Q)
	rP.AtLevel(ModDownLevelP).INTTLazy(c0OutQP.P, c0OutQP.P)
	rP.AtLevel(ModDownLevelP).INTTLazy(c1OutQP.P, c1OutQP.P)

	rQ.ModDown(rP.AtSingleLevel(ModDownLevelP), c0OutQP.Q, c0OutQP.P[ModDownLevelP:ModDownLevelP+1], BuffQ[0], BuffP[0], c0OutQP.Q)
	rQ.ModDown(rP.AtSingleLevel(ModDownLevelP), c1OutQP.Q, c1OutQP.P[ModDownLevelP:ModDownLevelP+1], BuffQ[0], BuffP[0], c1OutQP.Q)
	rP.AtLevel(ModDownLevelP).DivRoundByLastModulus(c0OutQP.P, c0OutQP.P)
	rP.AtLevel(ModDownLevelP).DivRoundByLastModulus(c1OutQP.P, c1OutQP.P)
	// // rQ.DivRoundByLastModulus(c0OutQP.Q, c0OutQP.Q)
	// rQ.DivRoundByLastModulus(c1OutQP.Q, c1OutQP.Q)

	// rQ.AtLevel(LevelQ-1).NTT(c0OutQP.Q, c0OutQP.Q)
	// rQ.AtLevel(LevelQ-1).NTT(c1OutQP.Q, c1OutQP.Q)

	// opOut.ResizeQ(LevelQ - 1)
	rQ.AtLevel(LevelQ).NTT(c0OutQP.Q, c0OutQP.Q)
	rQ.AtLevel(LevelQ).NTT(c1OutQP.Q, c1OutQP.Q)
	rP.AtLevel(ModDownLevelP-1).NTT(c0OutQP.P, c0OutQP.P)
	rP.AtLevel(ModDownLevelP-1).NTT(c1OutQP.P, c1OutQP.P)

	return
}

// The input ciphertext is assumed to be at level Q, with an additional level p0.
// The input P should be stored in the buffer of BuffP[0] and BuffP[1]
func MultiplyByDiagMatrixRescaleFirst(eval EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	// opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP
	ModDownLevelP := 0

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	// QiOverF := params.QiOverflowMargin(LevelQ)
	// PiOverF := params.PiOverflowMargin(LevelP)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	// ct0TimesP := BuffQ[0] // ct0 * P mod Q
	// ct0TimesPModP := BuffP[0]
	ct0P := c0OutQP.P.Clone()
	ct1P := c1OutQP.P.Clone()
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	// a part
	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)
		invGalEl := params.ModInvGaloisElement(galEl)

		var evk *rlwe.GaloisKey
		var err error
		if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
			return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		}

		if evk.LevelP() != LevelP {
			return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		}

		index := eval.AutomorphismIndex(galEl)
		// should prevent the inverse of pt here
		invIndex := eval.AutomorphismIndex(invGalEl)

		pt := matrix.Vec[k]
		// multiply by the plaintext matrix and the rescale
		rQ.AutomorphismNTTWithIndex(pt.Q, invIndex, tmp0QP.Q)
		rP.AutomorphismNTTWithIndex(pt.P, invIndex, tmp0QP.P)
		// tmp0QP.Q.Copy(&pt.Q)
		// tmp0QP.P.Copy(&pt.P)
		// fmt.Println("tmp0QP.Q:", tmp0QP.Q[0][:5])
		// fmt.Println("tmp0QP.P:", tmp0QP.P[0][:5])
		// fmt.Println("--------------------------------")

		// invrot(pt) * ct
		rQ.MulCoeffsMontgomery(ctIn.Q[1], tmp0QP.Q, tmp1QP.Q)
		rQ.MulCoeffsMontgomery(ctIn.Q[0], tmp0QP.Q, tmp0QP.Q)
		rP.MulCoeffsMontgomery(*ct1P, tmp0QP.P, tmp1QP.P)
		rP.MulCoeffsMontgomery(*ct0P, tmp0QP.P, tmp0QP.P)

		// invrot(pt) * ct / p0
		rQ.ModDownNTT(rP.AtLevel(ModDownLevelP), tmp0QP.Q, tmp0QP.P, cQP.Q[0], cQP.P[0], BuffQ[0])
		rQ.ModDownNTT(rP.AtLevel(ModDownLevelP), tmp1QP.Q, tmp1QP.P, cQP.Q[0], cQP.P[0], BuffQ[1])

		// store invrot(pt) * c0 / p0
		// BuffQ[0].Copy(&cQP.Q[0])
		// BuffQ[1].Copy(&cQP.Q[1])

		// rQ.INTT(cQP.Q[0], cQP.Q[0])
		// rQ.PolyToBigintCentered(cQP.Q[0], 1, bigInts)
		// fmt.Println("bigs after pt mult cQP:", bigInts[:5])
		// rQ.NTT(cQP.Q[0], cQP.Q[0])

		if false {
			// decompose first
			evalDiag.FillHoistingBuffer(LevelQ, LevelP, BuffQ[1], true, buf)
			// fmt.Println("evk a part:", evk.GadgetCiphertext.At(0, 0).Q[1][0][:5])

			// hybrid key switching
			if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
				return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
			}

		} else {
			// wrapped gadget product
			if err = eval.GadgetProductLazy(LevelQ, true, BuffQ[1], true, &evk.GadgetCiphertext, cQP); err != nil {
				return fmt.Errorf("eval.GadgetProductLazy: %w", err)
			}
		}
		rQ.MulScalarBigintThenAdd(BuffQ[0], rP.Modulus(), cQP.Q[0])
		// rQ.Reduce(cQP.Q[0], cQP.Q[0])
		// rQ.Reduce(cQP.Q[1], cQP.Q[1])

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

		rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
		rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	eval.ModDownNTT(LevelQ, LevelP, c0OutQP.Q, c0OutQP.P, c0OutQP.Q)
	eval.ModDownNTT(LevelQ, LevelP, c1OutQP.Q, c1OutQP.P, c1OutQP.Q)
	// rQ.ModDown(rP.AtSingleLevel(ModDownLevelP), c0OutQP.Q, c0OutQP.P[ModDownLevelP:ModDownLevelP+1], BuffQ[0], BuffP[0], c0OutQP.Q)
	// rQ.ModDown(rP.AtSingleLevel(ModDownLevelP), c1OutQP.Q, c1OutQP.P[ModDownLevelP:ModDownLevelP+1], BuffQ[0], BuffP[0], c1OutQP.Q)
	// rP.AtLevel(ModDownLevelP).DivRoundByLastModulus(c0OutQP.P, c0OutQP.P)
	// rP.AtLevel(ModDownLevelP).DivRoundByLastModulus(c1OutQP.P, c1OutQP.P)
	// // rQ.DivRoundByLastModulus(c0OutQP.Q, c0OutQP.Q)
	// rQ.DivRoundByLastModulus(c1OutQP.Q, c1OutQP.Q)

	ct0P = nil
	ct1P = nil

	return
}

// This implements the aggregated hybrid key-switching technique for the diagonal matrix multiplication. By aggregation, the hoisting technique can be applied to the entire matrix multiplication.
func MultiplyByDiagMatrixAggregatedHybridKeySwitching(eval EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, EvkAggregatedGaloisKeys structs.Map[uint64, rlwe.GaloisKey], opOut *rlwe.Ciphertext) (err error) {
	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()
	BuffCt := eval.GetBuffCt()

	*opOut.MetaData = *ctIn.MetaData
	// opOut.Scale = opOut.Scale.Mul(matrix.Scale)

	params := eval.GetRLWEParameters()

	LevelQ := min(opOut.Level(), min(ctIn.Level(), matrix.LevelQ))
	LevelP := matrix.LevelP
	// ModDownLevelP := 0

	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	// QiOverF := params.QiOverflowMargin(LevelQ)
	// PiOverF := params.PiOverflowMargin(LevelP)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	ct0TimesP := BuffQ[0] // ct0 * P mod Q

	// ct0TimesPModP := BuffP[0]
	ct0P := c0OutQP.P.Clone()
	ct1P := c1OutQP.P.Clone()
	tmp0QP := ring.Point{Q: BuffQ[1], P: BuffP[1]}
	// tmp1QP := ring.Point{Q: BuffQ[2], P: BuffP[2]}

	rQ.MulScalarBigint(ctIn.Q[0], rP[1:].Modulus(), ct0TimesP) // P*c0
	rP.MulScalarBigint(*ct0P, rP[1:].Modulus(), *ct0P)         // P*c0

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	BuffCt.Q[0].CopyLvl(LevelQ, &ctIn.Q[0])
	BuffCt.Q[1].CopyLvl(LevelQ, &ctIn.Q[1])
	BuffCt.Q[1][LevelQ+1].Copy(&(*ct1P)[0])

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	// a part
	evalDiag.FillHoistingBuffer(LevelQ, LevelP, BuffCt.Q[1], true, buf)

	// fullRQ := params.FullRingQ()
	// fullPoly := fullRQ.NewRNSPoly()
	// copy(fullPoly, BuffCt.Q[1])
	// fullRQ.INTT(fullPoly, fullPoly)
	// fullRQ.AtLevel(LevelQ).PolyToBigintCentered(fullPoly, 1, bigInts)
	// fmt.Println("bigs:", bigInts[:5])

	// rQP := append(rQ, rP...)
	// polyQP := rQP.NewRNSPoly()
	// copy(polyQP[:LevelQ+1], buf[2].Q)
	// copy(polyQP[LevelQ+1:], buf[2].P)
	// rQP.INTT(polyQP, polyQP)
	// rQP.PolyToBigintCentered(polyQP, 1, bigInts)
	// fmt.Println("bigs:", bigInts[:5])
	{
		// evk, _ := EvkAggregatedGaloisKeys[1]
		// if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
		// 	return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
		// }
		// copy(polyQP[:LevelQ+1], cQP.Q[0])
		// copy(polyQP[LevelQ+1:], cQP.P[0])
		// rQP.INTT(polyQP, polyQP)
		// rQP.PolyToBigintCentered(polyQP, 1, bigInts)
		// fmt.Println("bigs after gadget product:", bigInts[:5])
	}

	for i, k := range keys {
		k &= (slots - 1)
		pt := matrix.Vec[k]

		if k == 0 {
			rQ.MulScalarBigint(ctIn.Q[1], rP[1:].Modulus(), cQP.Q[0])
			rP.MulScalarBigint(*ct1P, rP[1:].Modulus(), cQP.P[0])

			if i == 0 {
				rQ.MulCoeffsMontgomery(ct0TimesP, pt.Q, c0OutQP.Q)
				rP.MulCoeffsMontgomery(*ct0P, pt.P, c0OutQP.P)
				rQ.MulCoeffsMontgomery(pt.Q, cQP.Q[0], c1OutQP.Q)
				rP.MulCoeffsMontgomery(pt.P, cQP.P[0], c1OutQP.P)
			} else {
				rQ.MulCoeffsMontgomeryThenAdd(ct0TimesP, pt.Q, c0OutQP.Q)
				rP.MulCoeffsMontgomeryThenAdd(*ct0P, pt.P, c0OutQP.P)
				rQ.MulCoeffsMontgomeryThenAdd(pt.Q, cQP.Q[0], c1OutQP.Q)
				rP.MulCoeffsMontgomeryThenAdd(pt.P, cQP.P[0], c1OutQP.P)
			}

			continue
		}

		galEl := params.GaloisElement(k)
		invGalEl := params.ModInvGaloisElement(galEl)

		var evk *rlwe.GaloisKey
		var err error
		var ok bool
		// if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
		// 	return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		// }
		if evk, ok = EvkAggregatedGaloisKeys[galEl]; !ok {
			return fmt.Errorf("GaloisKey[%d] is not found in EvkAggregatedGaloisKeys", galEl)
		}

		if evk.LevelP() != LevelP {
			return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		}

		index := eval.AutomorphismIndex(galEl)
		invIndex := eval.AutomorphismIndex(invGalEl)

		// pt := matrix.Vec[k]
		rQ.AutomorphismNTTWithIndex(pt.Q, invIndex, tmp0QP.Q)
		rP.AutomorphismNTTWithIndex(pt.P, invIndex, tmp0QP.P)

		if err = eval.GadgetProductHoistedLazy(LevelQ, true, buf, &evk.GadgetCiphertext, cQP); err != nil {
			return fmt.Errorf("eval.GadgetProductHoistedLazy: %w", err)
		}

		rQ.MulCoeffsMontgomeryThenAdd(tmp0QP.Q, ct0TimesP, cQP.Q[0])
		rP.AtLevel(0).MulCoeffsMontgomeryThenAdd(tmp0QP.P, *ct0P, cQP.P[0])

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
		// rQ.INTT(c0OutQP.Q, c0OutQP.Q)
		// rQ.PolyToBigintCentered(c0OutQP.Q, 1, bigInts)
		// fmt.Println(i, "Big ints for C0OutQP.Q:", bigInts[:5])
		// rQ.NTT(c0OutQP.Q, c0OutQP.Q)

		rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
		rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)
	}

	eval.ModDownNTT(LevelQ, LevelP, c0OutQP.Q, c0OutQP.P, c0OutQP.Q)
	eval.ModDownNTT(LevelQ, LevelP, c1OutQP.Q, c1OutQP.P, c1OutQP.Q)

	// bigInts := make([]big.Int, params.N())
	// rQ.INTT(c0OutQP.Q, c0OutQP.Q)
	// rQ.PolyToBigintCentered(c0OutQP.Q, 1, bigInts)
	// fmt.Println("Big ints for C0OutQP.Q:", bigInts[:5])
	// rQ.NTT(c0OutQP.Q, c0OutQP.Q)

	// fmt.Println("opout level after aggregated hybrid key-switching:", opOut.Level())
	ct0P = nil
	ct1P = nil
	return
}

func MergePreRotatedCiphertexts(eval EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, monomials map[int]ring.Point, ctIn *rlwe.Ciphertext, indices []int, isFirstStCOrLastCtS bool, buf rlwe.HoistingBuffer, ctPreRot map[int]*rlwe.Ciphertext, ctOut *rlwe.Ciphertext) (err error) {
	logRank := eval.GetRLWEParameters().LogN() - 1 - ctIn.LogDimensions.Cols
	logLenIndices := int(math.Ceil(math.Log2(float64(len(indices)))))
	logGap := logRank - logLenIndices
	if isFirstStCOrLastCtS {
		logGap -= 1
	}
	// fmt.Println("logGap:", logGap, "logRank:", logRank, "logLenIndices:", logLenIndices, "len(indices):", len(indices))
	gap := 1 << logGap

	ctOut.MetaData = ctIn.MetaData
	params := eval.GetRLWEParameters()
	rQ := params.RingQAtLevel(ctIn.LevelQ())
	levelP := params.MaxLevelP()
	rP := params.RingPAtLevel(levelP)
	// fmt.Println("ctInLevelQ:", ctIn.LevelQ(), "ctInLevelP", levelP)

	// tmp0QP := ring.Point{Q: eval.GetBuffQ()[0], P: eval.GetBuffP()[0]}
	tmp1QP := ring.Point{Q: eval.GetBuffQ()[1], P: eval.GetBuffP()[1]}
	tmp2QP := ring.Point{Q: eval.GetBuffQ()[2], P: eval.GetBuffP()[2]}
	tmp3QP := ring.Point{Q: eval.GetBuffQ()[3], P: eval.GetBuffP()[3]}

	for i := range indices {
		// fmt.Println("merging ciphertexts i:", indices[i])
		if i == 0 {
			// rQ.INTT(ctPreRot[indices[i]].Q[0], tmp2QP.Q)
			// rP.INTT(ctPreRot[indices[i]].P[0], tmp2QP.P)
			// rQ.INTT(ctPreRot[indices[i]].Q[1], tmp3QP.Q)
			// rP.INTT(ctPreRot[indices[i]].P[1], tmp3QP.P)

			tmp2QP.Q.Copy(&ctPreRot[indices[i]].Q[0])
			tmp2QP.P.Copy(&ctPreRot[indices[i]].P[0])
			tmp3QP.Q.Copy(&ctPreRot[indices[i]].Q[1])
			tmp3QP.P.Copy(&ctPreRot[indices[i]].P[1])
		} else {
			monomial := monomials[i*gap]
			// fmt.Println("indices[i]:", indices[i], "gap:", gap)
			// fmt.Println("monomial.LevelQ():", monomial.LevelQ(), "monomial.LevelP():", monomial.LevelP())
			// fmt.Println("ctPreRot[indices[i]].LevelQ():", ctPreRot[indices[i]].LevelQ(), "ctPreRot[indices[i]].LevelP():", ctPreRot[indices[i]].LevelP())
			rQ.MulCoeffsMontgomeryThenAdd(monomial.Q, ctPreRot[indices[i]].Q[0], tmp2QP.Q)
			rP.MulCoeffsMontgomeryThenAdd(monomial.P, ctPreRot[indices[i]].P[0], tmp2QP.P)
			rQ.MulCoeffsMontgomeryThenAdd(monomial.Q, ctPreRot[indices[i]].Q[1], tmp3QP.Q)
			rP.MulCoeffsMontgomeryThenAdd(monomial.P, ctPreRot[indices[i]].P[1], tmp3QP.P)

			// rQ.Reduce(tmp2QP.Q, tmp2QP.Q)
			// rP.Reduce(tmp2QP.P, tmp2QP.P)
			// rQ.Reduce(tmp3QP.Q, tmp3QP.Q)
			// rP.Reduce(tmp3QP.P, tmp3QP.P)

			// bigInts := make([]big.Int, params.N())
			// rQ.IMForm(monomial.Q, tmp0QP.Q)
			// rQ.INTT(tmp0QP.Q, tmp0QP.Q)
			// rQ.PolyToBigintCentered(tmp0QP.Q, 1, bigInts)
			// // fmt.Println("bigInts:", bigInts)

			// rQ.MulCoeffsMontgomery(monomial.Q, ctPreRot[indices[i]].Q[0], tmp0QP.Q)
			// rP.MulCoeffsMontgomery(monomial.P, ctPreRot[indices[i]].P[0], tmp0QP.P)
			// rQ.INTT(tmp0QP.Q, tmp0QP.Q)
			// rP.INTT(tmp0QP.P, tmp0QP.P)

			// rQ.PolyToBigintCentered(tmp0QP.Q, 1, bigInts)
			// fmt.Println("bigInts:", bigInts[:5])
			// rP.PolyToBigintCentered(tmp0QP.P, 1, bigInts)
			// fmt.Println("bigInts:", bigInts[:5])

			// rQ.INTT(ctPreRot[indices[i]].Q[0], tmp0QP.Q)
			// rP.INTT(ctPreRot[indices[i]].P[0], tmp0QP.P)
			// rQ.MultByMonomial(tmp0QP.Q, gap*i, tmp1QP.Q)
			// rP.MultByMonomial(tmp0QP.P, gap*i, tmp1QP.P)
			// rQ.PolyToBigintCentered(tmp1QP.Q, 1, bigInts)
			// fmt.Println("bigInts:", bigInts[:5])
			// rP.PolyToBigintCentered(tmp1QP.P, 1, bigInts)
			// fmt.Println("bigInts:", bigInts[:5])

			// rQ.Add(tmp1QP.Q, tmp2QP.Q, tmp2QP.Q)
			// rP.Add(tmp1QP.P, tmp2QP.P, tmp2QP.P)
			// rQ.INTT(ctPreRot[indices[i]].Q[1], tmp0QP.Q)
			// rP.INTT(ctPreRot[indices[i]].P[1], tmp0QP.P)
			// rQ.MultByMonomial(tmp0QP.Q, gap*i, tmp1QP.Q)
			// rP.MultByMonomial(tmp0QP.P, gap*i, tmp1QP.P)
			// rQ.Add(tmp1QP.Q, tmp3QP.Q, tmp3QP.Q)
			// rP.Add(tmp1QP.P, tmp3QP.P, tmp3QP.P)
		}
	}

	// rQ.ModDown(rP, tmp2QP.Q, tmp2QP.P, tmp1QP.Q, tmp1QP.P, ctOut.Q[0])
	// rQ.ModDown(rP, tmp3QP.Q, tmp3QP.P, tmp1QP.Q, tmp1QP.P, ctOut.Q[1])
	// rQ.NTT(ctOut.Q[0], ctOut.Q[0])
	// rQ.NTT(ctOut.Q[1], ctOut.Q[1])
	// eval.ModDownNTT(ctIn.LevelQ(), levelP, tmp2QP.Q, tmp2QP.P, ctOut.Q[0])
	// eval.ModDownNTT(ctIn.LevelQ(), levelP, tmp3QP.Q, tmp3QP.P, ctOut.Q[1])

	// eval.GetBuffCt().P[0].Copy(&tmp2QP.P)
	// ctOut.Q[0].Copy(&tmp2QP.Q)
	rQ.ModDownNTT(rP, tmp2QP.Q, tmp2QP.P, tmp1QP.Q, tmp1QP.P, ctOut.Q[0]) // Q[0] to double hoisting
	rQ.ModDownNTT(rP, tmp3QP.Q, tmp3QP.P, tmp1QP.Q, tmp1QP.P, ctOut.Q[1])
	return
}

// Construct `sum(i, pt[i] * inv-rho(X^i))`
func MergeDiagonalPlaintexts(eval EvaluatorForLinearTransformation, cols int, rho int, rotN3 []int, isFirstStCOrLastCtS bool, pts map[int]ring.Point, opOut *ring.Point) (err error) {
	logN := opOut.LogN()
	N := opOut.N()
	logRank := logN - 1 - cols
	logLenRotN3 := int(math.Ceil(math.Log2(float64(len(rotN3)))))
	logGap := logRank - logLenRotN3
	// fmt.Println("logGap:", logGap, "logRank:", logRank, "logLenRotN3:", logLenRotN3, "len(rotN3):", len(rotN3), "cols:", cols)
	if !isFirstStCOrLastCtS {
		// fmt.Println("isFirstStCOrLastCtS is false, so logGap is increased by 1")
		logGap += 1
	}
	gap := 1 << logGap

	params := eval.GetRLWEParameters()

	rQ := params.RingQ()
	levelP := params.MaxLevelP()
	rP := params.RingPAtLevel(levelP)
	tmp0QP := ring.Point{Q: eval.GetBuffQ()[3], P: eval.GetBuffP()[3]}
	tmp1QP := ring.Point{Q: eval.GetBuffQ()[4], P: eval.GetBuffP()[4]}

	// bigInts := make([]big.Int, params.N())
	// cnt := 0
	opOut.Q.Zero()
	opOut.P.Zero()
	levelQ := 0
	for i := range rotN3 {
		// if i != 0 {
		// 	continue
		// }
		if pt, ok := pts[rotN3[i]]; ok {

			levelQt := pt.LevelQ()
			if levelQt < 0 {
				fmt.Println("skipped")
				continue
			}
			levelQ = levelQt
			// fmt.Println("i:", i)
			// rho_k (X^i) = X^(i * 5^k), therefore the monomial to multiply is -gap * i * 5^k
			fiveToK := int(ring.ModExpPow2(5, uint64(rho), uint64(2*N)))

			rQ.AtLevel(levelQ).IMForm(pt.Q, tmp0QP.Q)
			rQ.AtLevel(levelQ).INTT(tmp0QP.Q, tmp0QP.Q)
			rP.IMForm(pt.P, tmp0QP.P)
			rP.INTT(tmp0QP.P, tmp0QP.P)
			// fmt.Println("tmp0QP.Q:", tmp0QP.Q[:5])

			rQ.AtLevel(levelQ).MultByMonomial(tmp0QP.Q, -(gap * i * fiveToK % (2 * N)), tmp1QP.Q)
			rP.MultByMonomial(tmp0QP.P, -(gap * i * fiveToK % (2 * N)), tmp1QP.P)
			// rQ.AtLevel(levelQ).PolyToBigintCentered(tmp1QP.Q, 1, bigInts)
			// fmt.Println("bigs:", bigInts[:5], "levelQ:", levelQ)

			rQ.AtLevel(levelQ).Add(opOut.Q, tmp1QP.Q, opOut.Q)
			rP.Add(opOut.P, tmp1QP.P, opOut.P)
			// fmt.Println("opOut.Q:", opOut.Q[:5])
			// }
			// rQ.AtLevel(levelQ).PolyToBigintCentered(opOut.Q, 1, bigInts)
			// fmt.Println("bigs after adding:", bigInts[:5], "levelQ:", levelQ)

		}
	}

	// fmt.Println("after merging plaintexts:", slices.Collect(maps.Keys(pts)))
	// rQ.AtLevel(levelQ).PolyToBigintCentered(opOut.Q, 1, bigInts)
	// if levelQ == 0 {
	// 	fmt.Println(pts)
	// 	fmt.Println()
	// } else {
	// 	fmt.Println("bigs:", bigInts[:15])
	// 	fmt.Println()
	// }

	rQ.AtLevel(levelQ).NTT(opOut.Q, opOut.Q)
	rQ.AtLevel(levelQ).MForm(opOut.Q, opOut.Q)
	rP.NTT(opOut.P, opOut.P)
	rP.MForm(opOut.P, opOut.P)
	return
}

// EvaluateOverModRaise evaluates a linear transformation whose input is the output of a
// ModRaise (one prime above the rescaling target). The plaintext multiplication and the
// main-chain rescaling both happen before the key switch, which is what lets the first
// linear transformation skip the post-key-switch rescale. See MultiplyByDiagMatrixOverModRaise.
func (eval LinearTransformationEvaluator) EvaluateOverModRaise(ctIn *rlwe.Ciphertext, linearTransformation *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	if opOut == nil {
		return fmt.Errorf("output is unallocated ciphertext")
	}

	nbRescales := 1

	LevelQin := min(ctIn.Level(), linearTransformation.LevelQ)
	LevelQ := LevelQin - nbRescales
	if LevelQ < 0 {
		return fmt.Errorf("cannot EvaluateOverModRaise: input level %d is too low to absorb %d rescaling(s)", LevelQin, nbRescales)
	}

	zV := rlwe.NewCiphertext(eval.GetRLWEParameters(), opOut.Degree(), LevelQ, 0)
	if err = MultiplyByDiagMatrixOverModRaise(eval.EvaluatorForLinearTransformation, eval.EvaluatorForDiagonalMatrix, ctIn, linearTransformation, buf, zV); err != nil {
		return fmt.Errorf("MultiplyByDiagMatrixOverModRaise: %w", err)
	}

	scale := ctIn.Scale.Mul(linearTransformation.Scale)
	for j := 0; j < nbRescales; j++ {
		scale = scale.Div(rlwe.NewScale(eval.GetRLWEParameters().Q()[LevelQin-j]))
	}
	zV.Scale = scale

	opOut.Copy(zV)

	return
}

func MultiplyByDiagMatrixOverModRaise(eval EvaluatorForLinearTransformation, evalDiag EvaluatorForDiagonalMatrix, ctIn *rlwe.Ciphertext, matrix *LinearTransformation, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	BuffQ := eval.GetBuffQ()
	BuffP := eval.GetBuffP()

	*opOut.MetaData = *ctIn.MetaData

	params := eval.GetRLWEParameters()

	nbRescales := 1 // OverModRaise consumes exactly one main-chain prime

	LevelQin := min(ctIn.Level(), matrix.LevelQ)
	LevelQ := min(opOut.Level(), LevelQin-nbRescales)
	LevelP := matrix.LevelP

	rQin := params.RingQAtLevel(LevelQin)
	rQ := params.RingQAtLevel(LevelQ)
	rP := params.RingPAtLevel(LevelP)

	opOut.ResizeQ(LevelQ)

	c0OutQP := ring.Point{Q: opOut.Q[0], P: BuffQ[5]}
	c1OutQP := ring.Point{Q: opOut.Q[1], P: BuffP[5]}

	ptInv := BuffQ[0] // sigma_k^{-1}(pt)
	c0r := BuffQ[1]   // rescale(c0 * sigma_k^{-1}(pt))
	c1r := BuffQ[2]   // rescale(c1 * sigma_k^{-1}(pt))

	cQP := &rlwe.Ciphertext{}
	cQP.Vector = &ring.Vector{}
	cQP.Q = BuffQ[3:5]
	cQP.P = BuffP[3:5]
	cQP.MetaData = &rlwe.MetaData{}
	cQP.MetaData.IsNTT = true

	slots := 1 << matrix.LogDimensions.Cols

	keys := slices.Collect(maps.Keys(matrix.Vec))
	slices.Sort(keys)

	var state bool
	if keys[0] == 0 {
		state = true
		keys = keys[1:]
	}

	for i, k := range keys {

		k &= (slots - 1)

		galEl := params.GaloisElement(k)
		invGalEl := params.ModInvGaloisElement(galEl)

		var evk *rlwe.GaloisKey
		var err error
		if evk, err = eval.CheckAndGetGaloisKey(galEl); err != nil {
			return fmt.Errorf("eval.CheckAndGetGaloisKey: %w", err)
		}

		if evk.LevelP() != LevelP {
			return fmt.Errorf("LinearTransformation.LevelP = %d != GaloiKey[%d].LevelP() = %d: ensure that the LevelP of the linear transformation is the same as the LevelP of the GaloisKeys", LevelP, galEl, evk.LevelP())
		}

		index := eval.AutomorphismIndex(galEl)
		invIndex := eval.AutomorphismIndex(invGalEl)

		pt := matrix.Vec[k]

		// OverModRaise, step 1: plaintext multiplication, applied to the ciphertext as it
		// comes out of the ModRaise (one prime above the rescaling target).
		rQin.AutomorphismNTTWithIndex(pt.Q, invIndex, ptInv)
		rQin.MulCoeffsMontgomery(ctIn.Q[0], ptInv, cQP.Q[0]) // c0 * sigma_k^{-1}(pt)
		rQin.MulCoeffsMontgomery(ctIn.Q[1], ptInv, cQP.Q[1]) // c1 * sigma_k^{-1}(pt)

		// OverModRaise, step 2: the main-chain rescaling. On the standard path this
		// rescaling happens after the key-switch (and after the first matrix); here it
		// happens before it, which is what lets the first matrix skip it.
		rQin.DivRoundByLastModulusManyNTT(nbRescales, cQP.Q[0], ptInv, c0r)
		rQin.DivRoundByLastModulusManyNTT(nbRescales, cQP.Q[1], ptInv, c1r)

		// OverModRaise, step 3: key-switch. It cannot be hoisted: the plaintext-multiplied
		// ciphertexts differ across the diagonals.
		if err = eval.GadgetProductLazy(LevelQ, true, c1r, true, &evk.GadgetCiphertext, cQP); err != nil {
			return fmt.Errorf("eval.GadgetProductLazy: %w", err)
		}
		rQ.MulScalarBigintThenAdd(c0r, rP.Modulus(), cQP.Q[0])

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

		// The gadget product's output is only lazily reduced (up to dnum * q_i, i.e. up to
		// ~2^62.6 for the 60-bit head prime and ~2^63.6 for the 61-bit P primes), and here
		// it is accumulated without any Montgomery multiplication (the plaintext
		// multiplication already happened, before the key-switch, so it cannot perform the
		// reduction that keeps the standard kernel bounded). Two iterations are therefore
		// already at the overflow boundary, so the accumulator has to be brought back into
		// range at every iteration. Measured cost of this Reduce: ~2% of the kernel.
		rQ.Reduce(c0OutQP.Q, c0OutQP.Q)
		rQ.Reduce(c1OutQP.Q, c1OutQP.Q)
		rP.Reduce(c0OutQP.P, c0OutQP.P)
		rP.Reduce(c1OutQP.P, c1OutQP.P)

	}

	eval.ModDownNTT(LevelQ, LevelP, c0OutQP.Q, c0OutQP.P, c0OutQP.Q)
	eval.ModDownNTT(LevelQ, LevelP, c1OutQP.Q, c1OutQP.P, c1OutQP.Q)

	if state {
		// The identity diagonal needs neither a rotation nor a key-switch, only the
		// plaintext multiplication and the rescaling.
		rQin.MulCoeffsMontgomery(ctIn.Q[0], matrix.Vec[0].Q, cQP.Q[0])
		rQin.MulCoeffsMontgomery(ctIn.Q[1], matrix.Vec[0].Q, cQP.Q[1])

		rQin.DivRoundByLastModulusManyNTT(nbRescales, cQP.Q[0], ptInv, c0r)
		rQin.DivRoundByLastModulusManyNTT(nbRescales, cQP.Q[1], ptInv, c1r)

		rQ.Add(c0OutQP.Q, c0r, c0OutQP.Q)
		rQ.Add(c1OutQP.Q, c1r, c1OutQP.Q)
	}

	return
}
