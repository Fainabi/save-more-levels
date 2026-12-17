package hefloat

import (
	"encoding/json"
	"fmt"
	"maps"
	"math"
	"math/big"
	"slices"

	"github.com/Pro7ech/lattigo/he"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
	"github.com/Pro7ech/lattigo/utils"
	"github.com/Pro7ech/lattigo/utils/bignum"
	"github.com/Pro7ech/lattigo/utils/structs"
)

// EvaluatorForDFT is an interface defining the set of methods required to instantiate a DFTEvaluator.
// The default hefloat.Evaluator is compliant to this interface.
type EvaluatorForDFT interface {
	rlwe.ParameterProvider
	he.EvaluatorForLinearTransformation
	Add(op0 *rlwe.Ciphertext, op1 rlwe.Operand, opOut *rlwe.Ciphertext) (err error)
	Sub(op0 *rlwe.Ciphertext, op1 rlwe.Operand, opOut *rlwe.Ciphertext) (err error)
	Mul(op0 *rlwe.Ciphertext, op1 rlwe.Operand, opOut *rlwe.Ciphertext) (err error)
	Conjugate(op0 *rlwe.Ciphertext, opOut *rlwe.Ciphertext) (err error)
	Rotate(op0 *rlwe.Ciphertext, k int, opOut *rlwe.Ciphertext) (err error)
	Rescale(op0 *rlwe.Ciphertext, opOut *rlwe.Ciphertext) (err error)
}

// DFTType is a type used to distinguish between different discrete Fourier transformations.
type DFTType int

// HomomorphicEncode (IDFT) and HomomorphicDecode (DFT) are two available linear transformations for homomorphic encoding and decoding.
const (
	HomomorphicEncode = DFTType(0) // Homomorphic Encoding (IDFT)
	HomomorphicDecode = DFTType(1) // Homomorphic Decoding (DFT)
)

// DFTFormat is a type used to distinguish between the
// different input/output formats of the Homomorphic DFT.
type DFTFormat int

const (
	// Standard: designates the regular DFT.
	// Example: [a+bi, c+di] -> DFT([a+bi, c+di])
	Standard = DFTFormat(0)
	// SplitRealAndImag: HomomorphicEncode will return the real and
	// imaginary part into separate ciphertexts, both as real vectors.
	// Example: [a+bi, c+di] -> DFT([a, c]) and DFT([b, d])
	SplitRealAndImag = DFTFormat(1)
	// RepackImagAsReal: behaves the same as SplitRealAndImag except that
	// if the ciphertext is sparsely packed (at most N/4 slots), HomomorphicEncode
	// will repacks the real part into the left N/2 slots and the imaginary part
	// into the right N/2 slots. HomomorphicDecode must be specified with the same
	// format for correctness.
	// Example: [a+bi, 0, c+di, 0] -> [DFT([a, b]), DFT([b, d])]
	RepackImagAsReal = DFTFormat(2)
)

// DFTMatrix is a struct storing the factorized IDFT, DFT matrices, which are
// used to homomorphically encode and decode a ciphertext respectively.
type DFTMatrix struct {
	DFTMatrixLiteral
	Matrices []*he.LinearTransformation
}

// DFTMatrixLiteral is a struct storing the parameters to generate the factorized DFT/IDFT matrices.
// This struct has mandatory and optional fields.
//
// Mandatory:
//   - Type: HomomorphicEncode (a.k.a. CoeffsToSlots) or HomomorphicDecode (a.k.a. SlotsToCoeffs)
//   - LogSlots: log2(slots)
//   - LevelQ: starting level of the linear transformation
//   - Levels: depth of the linear transform (i.e. the degree of factorization of the encoding matrix)
//
// Optional:
//   - Format: which post-processing (if any) to apply to the DFT.
//   - Scaling: constant by which the matrix is multiplied
//   - BitReversed: if true, then applies the transformation bit-reversed and expects bit-reversed inputs
type DFTMatrixLiteral struct {
	// Mandatory
	Type     DFTType
	LogSlots int
	LevelQ   int
	LevelP   int
	Levels   []int
	// Optional
	Format                DFTFormat  // Default: standard.
	Scaling               *big.Float // Default 1.0.
	BitReversed           bool       // Default: False.
	CompactAKS            bool       // Default: False.
	OverModRaise          bool       // Default: False.
	AggregatedSecondLevel bool       // Default: False.
	AggregatedFirstLayer  bool       // Default: False.
	TBSGS                 bool       // Default: False.
	TraceHoisting         bool       // Default: False.
	MergeIndex            []int      // To tell evaluator which matrices to collapse
	TinyStepLogGap        int
}

// Depth returns the number of levels allocated to the linear transform.
// If actual == true then returns the number of moduli consumed, else
// returns the factorization depth.
func (d DFTMatrixLiteral) Depth(actual bool) (depth int) {
	if actual {
		depth = len(d.Levels)
	} else {
		for _, d := range d.Levels {
			depth += d
		}
	}
	return
}

func (d DFTMatrixLiteral) BSGSIndexAtLevel(params Parameters, level int) (index map[int][]int, rotN1, rotN2, total []int) {

	rotations := []int{}

	imgRepack := d.Format == RepackImagAsReal

	logSlots := d.LogSlots
	logN := params.LogN()
	slots := 1 << logSlots
	dslots := slots
	if logSlots < logN-1 && imgRepack {
		dslots <<= 1
		if d.Type == HomomorphicEncode {
			rotations = append(rotations, slots)
		}
	}

	indexCtS := d.computeBootstrappingDFTIndexMap(logN)

	pVec := indexCtS[level]

	total = slices.Collect(maps.Keys(pVec))
	GiantStep := he.OptimalLinearTransformationGiantStep(slices.Collect(maps.Keys(pVec)), dslots)
	index, rotN1, rotN2 = he.BSGSIndex(slices.Collect(maps.Keys(pVec)), dslots, GiantStep)

	return
}

func (d DFTMatrixLiteral) TSBSGSIndexAtLevel(params Parameters, level int) (index map[int]map[int][]int, rotN1, rotN2, rotN3, total []int) {
	rotations := []int{}

	imgRepack := d.Format == RepackImagAsReal

	logSlots := d.LogSlots
	logN := params.LogN()
	slots := 1 << logSlots
	dslots := slots
	if logSlots < logN-1 && imgRepack {
		dslots <<= 1
		if d.Type == HomomorphicEncode {
			rotations = append(rotations, slots)
		}
	}

	indexCtS := d.computeBootstrappingDFTIndexMap(logN)

	pVec := indexCtS[level]
	logRank := params.LogMaxSlots() - logSlots
	if (level == 0 && d.Type == HomomorphicDecode) || (level+1 == len(indexCtS) && d.Type == HomomorphicEncode) {
		logRank--
	}
	GiantStep, BabyStep := he.OptimalLinearTransformationGiantStepWithTinyStep(slices.Collect(maps.Keys(pVec)), dslots, logRank)
	if BabyStep == 0 {
		_, rotN1, rotN2 = he.BSGSIndex(slices.Collect(maps.Keys(pVec)), dslots, GiantStep)
		rotN3 = []int{}
		total = slices.Collect(maps.Keys(pVec))
		return
	}

	index, rotN1, rotN2, rotN3 = he.TSBSGSIndex(slices.Collect(maps.Keys(pVec)), dslots, GiantStep, BabyStep)
	total = slices.Collect(maps.Keys(pVec))
	return
}

// GaloisElements returns the list of rotations performed during the CoeffsToSlot operation.
func (d DFTMatrixLiteral) GaloisElements(params Parameters) (galEls []uint64) {

	if d.LogSlots < d.Depth(false) {
		panic(fmt.Errorf("invalid DFTMatrixLiteral: LogSlots=%d < factorization depth=%v", d.LogSlots, d.Levels))
	}

	rotations := []int{}

	imgRepack := d.Format == RepackImagAsReal

	logSlots := d.LogSlots
	logN := params.LogN()
	slots := 1 << logSlots
	dslots := slots
	if logSlots < logN-1 && imgRepack {
		dslots <<= 1
		if d.Type == HomomorphicEncode {
			rotations = append(rotations, slots)
		}
	}

	indexCtS := d.computeBootstrappingDFTIndexMap(logN)

	// Coeffs to Slots rotations
	for i, pVec := range indexCtS {
		if i <= 1 && (d.CompactAKS || d.AggregatedFirstLayer) && d.Type == HomomorphicEncode {
			for j := range pVec {
				if !slices.Contains(rotations, j) {
					rotations = append(rotations, j)
				}
			}
		} else if i == 0 && d.OverModRaise && d.Type == HomomorphicEncode {
			// The OverModRaise kernel rotates after the key switch, so it needs one
			// rotation key per diagonal of the first matrix (no BSGS sharing).
			for j := range pVec {
				if !slices.Contains(rotations, j) {
					rotations = append(rotations, j)
				}
			}
		} else if d.TBSGS {
			// fmt.Println("hypercube expansion galois elements")
			logRank := params.LogMaxSlots() - logSlots
			if i == 0 && d.Type == HomomorphicDecode {
				logRank--
			}

			GiantStep, tinyStep := he.OptimalLinearTransformationGiantStepWithTinyStep(slices.Collect(maps.Keys(pVec)), dslots, logRank)
			rotations = addMatrixRotToListWithTinyStep(pVec, rotations, GiantStep, tinyStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)

			// index, rotN1, rotN2, rotN3 := he.TSBSGSIndex(slices.Collect(maps.Keys(pVec)), dslots, GiantStep, tinyStep)
			// fmt.Println("dslots:", dslots, "GiantStep:", GiantStep, "tinyStep:", tinyStep, "logRank:", logRank, "slots:", slots, "logSlots:", logSlots, "i:", i)
			// fmt.Println("index:", index)
			// fmt.Println("rotN1:", rotN1)
			// fmt.Println("rotN2:", rotN2)
			// fmt.Println("rotN3:", rotN3)
			// fmt.Println("rots:", addMatrixRotToListWithTinyStep(pVec, []int{}, GiantStep, tinyStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack))
			// rotations = addMatrixRotToList(pVec, rotations, GiantStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)
		} else {
			GiantStep := he.OptimalLinearTransformationGiantStep(slices.Collect(maps.Keys(pVec)), dslots)
			rotations = addMatrixRotToList(pVec, rotations, GiantStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)
		}
	}

	if d.TBSGS {
		rotations = append(rotations, 0)
	}

	return params.GaloisElements(rotations)
}

// GaloisElementsForCompactAKS returns the list of rotations performed during the CoeffsToSlot operation for CompactAKS.
func (d DFTMatrixLiteral) GaloisElementsForCompactAKS(params Parameters, full bool) (galEls []uint64) {

	if d.LogSlots < d.Depth(false) {
		panic(fmt.Errorf("invalid DFTMatrixLiteral: LogSlots=%d < factorization depth=%v", d.LogSlots, d.Levels))
	}

	rotations := []int{}

	imgRepack := d.Format == RepackImagAsReal

	logSlots := d.LogSlots
	logN := params.LogN()
	slots := 1 << logSlots
	dslots := slots
	if logSlots < logN-1 && imgRepack {
		dslots <<= 1
		if d.Type == HomomorphicEncode {
			rotations = append(rotations, slots)
		}
	}

	indexCtS := d.computeBootstrappingDFTIndexMap(logN)

	// Coeffs to Slots rotations
	for i, pVec := range indexCtS {
		if i < 1 && d.CompactAKS {
			if full {
				for j := range pVec {
					if !slices.Contains(rotations, j) {
						rotations = append(rotations, j)
					}
				}
			} else {
				continue
			}
		} else if i == 1 && d.CompactAKS {
			if d.AggregatedSecondLevel && !full {
				continue
			}
			for j := range pVec {
				if !slices.Contains(rotations, j) {
					rotations = append(rotations, j)
				}
			}
		} else if d.TBSGS {
			logRank := params.LogMaxSlots() - logSlots
			if i+1 == len(indexCtS) && d.Type == HomomorphicEncode {
				logRank--
			}

			GiantStep, tinyStep := he.OptimalLinearTransformationGiantStepWithTinyStep(slices.Collect(maps.Keys(pVec)), dslots, logRank)
			rotations = addMatrixRotToListWithTinyStep(pVec, rotations, GiantStep, tinyStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)
			// rotations = addMatrixRotToList(pVec, rotations, GiantStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)
		} else {
			GiantStep := he.OptimalLinearTransformationGiantStep(slices.Collect(maps.Keys(pVec)), dslots)
			rotations = addMatrixRotToList(pVec, rotations, GiantStep, slots, d.Type == HomomorphicDecode && logSlots < logN-1 && i == 0 && imgRepack)
		}
	}

	if d.TBSGS {
		rotations = append(rotations, 0)
	}

	return params.GaloisElements(rotations)
}

// MarshalBinary returns a JSON representation of the the target DFTMatrixLiteral on a slice of bytes.
// See `Marshal` from the `encoding/json` package.
func (d DFTMatrixLiteral) MarshalBinary() (data []byte, err error) {
	return json.Marshal(d)
}

// UnmarshalBinary reads a JSON representation on the target DFTMatrixLiteral struct.
// See `Unmarshal` from the `encoding/json` package.
func (d *DFTMatrixLiteral) UnmarshalBinary(data []byte) error {
	return json.Unmarshal(data, d)
}

// DFTEvaluator is an evaluator providing an API for homomorphic DFT.
// All fields of this struct are public, enabling custom instantiations.
type DFTEvaluator struct {
	EvaluatorForDFT
	*he.LinearTransformationEvaluator
	parameters               Parameters
	CompactAKSEvks           structs.Map[uint64, rlwe.VectorQP]
	AggregatedCtSBypassKeys  structs.Map[uint64, rlwe.VectorQP]
	AggregatedGaloisKeys     structs.Map[uint64, rlwe.GaloisKey]
	AggregatedFirstLayerKeys structs.Map[uint64, rlwe.GaloisKey]
	TraceEvaluator           *rlwe.Evaluator
	Monomials                map[int]ring.Point
}

// NewDFTEvaluator instantiates a new DFTEvaluator.
// The default hefloat.Evaluator is compliant to the EvaluatorForDFT interface.
func NewDFTEvaluator(params Parameters, eval EvaluatorForDFT) *DFTEvaluator {
	dfteval := new(DFTEvaluator)
	dfteval.EvaluatorForDFT = eval
	dfteval.LinearTransformationEvaluator = he.NewLinearTransformationEvaluator(eval)
	dfteval.parameters = params
	return dfteval
}

// precompute monomials for the given indices
func (eval *DFTEvaluator) PrecomputeMonomials(indices []int) (err error) {
	monomials := make(map[int]ring.Point)
	params := eval.GetRLWEParameters()
	rQ := params.RingQ()
	rP := params.RingP()

	for _, i := range indices {
		if _, ok := monomials[i]; !ok {
			monomial := ring.NewPoint(params.N(), rQ.Level(), rP.Level())
			for j := 0; j < rQ.Level()+1; j++ {
				monomial.Q.At(j)[i] = 1
			}
			for j := 0; j < rP.Level()+1; j++ {
				monomial.P.At(j)[i] = 1
			}
			rQ.NTT(monomial.Q, monomial.Q)
			rP.NTT(monomial.P, monomial.P)
			rQ.MForm(monomial.Q, monomial.Q)
			rP.MForm(monomial.P, monomial.P)

			monomials[i] = *monomial
		}
	}

	eval.Monomials = monomials
	return
}

// NewDFTMatrixFromLiteral generates the factorized DFT/IDFT matrices for the homomorphic encoding/decoding.
func NewDFTMatrixFromLiteral(params Parameters, d DFTMatrixLiteral, encoder *Encoder) (*DFTMatrix, error) {

	if d.LogSlots < d.Depth(false) {
		return nil, fmt.Errorf("invalid DFTMatrixLiteral: LogSlots=%d < factorization depth=%v", d.LogSlots, d.Levels)
	}

	logSlots := d.LogSlots
	logdSlots := logSlots
	if maxLogSlots := params.LogMaxDimensions().Cols; logdSlots < maxLogSlots && d.Format == RepackImagAsReal {
		logdSlots++
	}

	// CoeffsToSlots vectors
	matrices := []*he.LinearTransformation{}
	pVecDFT := d.GenMatrices(params.LogN(), params.EncodingPrecision())

	nbModuliPerRescale := params.LevelsConsumedPerRescaling()

	LevelQ := d.LevelQ
	var idx int
	for i := range d.Levels {

		scale := rlwe.NewScale(params.Q()[LevelQ])

		for j := 1; j < nbModuliPerRescale; j++ {
			scale = scale.Mul(rlwe.NewScale(params.Q()[LevelQ-j]))
		}

		if d.Levels[i] > 1 {
			y := new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(1)
			y.Quo(y, new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(int64(d.Levels[i])))

			scale.Value = *bignum.Pow(&scale.Value, y)
		}

		for j := 0; j < d.Levels[i]; j++ {

			ltparams := he.LinearTransformationParameters{
				Indexes:        pVecDFT[idx].Indexes(),
				LevelQ:         LevelQ,
				LevelP:         d.LevelP,
				Scale:          scale,
				LogDimensions:  ring.Dimensions{Rows: 0, Cols: logdSlots},
				SparselyPacked: d.TBSGS,
			}

			if i == 0 && d.Type == HomomorphicDecode {
				ltparams.FirstCtSOrLastStC = true
			}
			if i+1 == len(d.Levels) && d.Type == HomomorphicEncode {
				ltparams.FirstCtSOrLastStC = true
			}
			mat := he.NewLinearTransformation(params, ltparams)

			// if d.TBSGS {
			// 	isFirstStC := i == 0 && d.Type == HomomorphicDecode
			// 	isLastCtS := d.Type == HomomorphicEncode && i == len(d.Levels)-1

			// 	rQ := params.RingQ().AtLevel(LevelQ)
			// 	rP := params.RingP().AtLevel(d.LevelP)
			// 	if err := he.EncodeLinearTransformationSparselyPacked[bignum.Complex](rQ, rP, encoder, pVecDFT[idx], mat, isFirstStC || isLastCtS); err != nil {
			// 		return nil, fmt.Errorf("cannot NewDFTMatrixFromLiteralSparselyPacked: %w", err)
			// 	}
			// } else {
			if err := he.EncodeLinearTransformation[bignum.Complex](encoder, pVecDFT[idx], mat); err != nil {
				return nil, fmt.Errorf("cannot NewDFTMatrixFromLiteral: %w", err)
			}
			// }

			matrices = append(matrices, mat)
			idx++
		}

		LevelQ -= nbModuliPerRescale
	}

	return &DFTMatrix{DFTMatrixLiteral: d, Matrices: matrices}, nil
}

func NewDFTMatrixFromLiteralNoBSGS(params Parameters, d DFTMatrixLiteral, encoder *Encoder) (*DFTMatrix, error) {

	if d.LogSlots < d.Depth(false) {
		return nil, fmt.Errorf("invalid DFTMatrixLiteral: LogSlots=%d < factorization depth=%v", d.LogSlots, d.Levels)
	}

	logSlots := d.LogSlots
	logdSlots := logSlots
	if maxLogSlots := params.LogMaxDimensions().Cols; logdSlots < maxLogSlots && d.Format == RepackImagAsReal {
		logdSlots++
	}

	// CoeffsToSlots vectors
	matrices := []*he.LinearTransformation{}
	pVecDFT := d.GenMatrices(params.LogN(), params.EncodingPrecision())

	nbModuliPerRescale := params.LevelsConsumedPerRescaling()

	LevelQ := d.LevelQ
	var idx int
	for i := range d.Levels {

		scale := rlwe.NewScale(params.Q()[LevelQ])

		for j := 1; j < nbModuliPerRescale; j++ {
			scale = scale.Mul(rlwe.NewScale(params.Q()[LevelQ-j]))
		}

		if d.Levels[i] > 1 {
			y := new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(1)
			y.Quo(y, new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(int64(d.Levels[i])))

			scale.Value = *bignum.Pow(&scale.Value, y)
		}

		for j := 0; j < d.Levels[i]; j++ {

			ltparams := he.LinearTransformationParameters{
				Indexes:       pVecDFT[idx].Indexes(),
				LevelQ:        LevelQ,
				LevelP:        d.LevelP,
				Scale:         scale,
				LogDimensions: ring.Dimensions{Rows: 0, Cols: logdSlots},
			}

			if i == 0 {
				ltparams.GiantStep = -1
			}

			mat := he.NewLinearTransformation(params, ltparams)

			if err := he.EncodeLinearTransformation[bignum.Complex](encoder, pVecDFT[idx], mat); err != nil {
				return nil, fmt.Errorf("cannot NewDFTMatrixFromLiteral: %w", err)
			}

			matrices = append(matrices, mat)
			idx++
		}

		LevelQ -= nbModuliPerRescale
	}

	return &DFTMatrix{DFTMatrixLiteral: d, Matrices: matrices}, nil
}

// NewDFTMatrixFromLiteralCompactAKS generates the factorized IDFT matrices for the homomorphic decoding, where the first matrix is CompactAKS.
func NewDFTMatrixFromLiteralCompactAKS(params Parameters, d DFTMatrixLiteral, encoder *Encoder) (*DFTMatrix, error) {

	if d.LogSlots < d.Depth(false) {
		return nil, fmt.Errorf("invalid DFTMatrixLiteral: LogSlots=%d < factorization depth=%v", d.LogSlots, d.Levels)
	}

	logSlots := d.LogSlots
	logdSlots := logSlots
	if maxLogSlots := params.LogMaxDimensions().Cols; logdSlots < maxLogSlots && d.Format == RepackImagAsReal {
		logdSlots++
	}

	// CoeffsToSlots vectors
	matrices := []*he.LinearTransformation{}
	pVecDFT := d.GenMatrices(params.LogN(), params.EncodingPrecision())

	nbModuliPerRescale := params.LevelsConsumedPerRescaling()

	LevelQ := d.LevelQ
	var idx int
	for i := range d.Levels {

		var scale rlwe.Scale
		if i <= 1 {
			p := big.NewInt(0).SetUint64(params.P()[1-i])
			q := big.NewInt(0).SetUint64(params.Q()[LevelQ])
			_ = q
			_ = p
			scale = rlwe.NewScale(p)
		} else {
			scale = rlwe.NewScale(params.Q()[LevelQ])
		}

		for j := 1; j < nbModuliPerRescale; j++ {
			scale = scale.Mul(rlwe.NewScale(params.Q()[LevelQ-j]))
		}

		if d.Levels[i] > 1 {
			y := new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(1)
			y.Quo(y, new(big.Float).SetPrec(scale.Value.Prec()).SetInt64(int64(d.Levels[i])))

			scale.Value = *bignum.Pow(&scale.Value, y)
		}

		for j := 0; j < d.Levels[i]; j++ {

			ltparams := he.LinearTransformationParameters{
				Indexes:        pVecDFT[idx].Indexes(),
				LevelQ:         LevelQ,
				LevelP:         d.LevelP,
				Scale:          scale,
				LogDimensions:  ring.Dimensions{Rows: 0, Cols: logdSlots},
				SparselyPacked: d.TBSGS,
			}

			if i <= 1 {
				ltparams.GiantStep = -1
			}

			mat := he.NewLinearTransformation(params, ltparams)

			if err := he.EncodeLinearTransformation[bignum.Complex](encoder, pVecDFT[idx], mat); err != nil {
				return nil, fmt.Errorf("cannot NewDFTMatrixFromLiteral: %w", err)
			}

			matrices = append(matrices, mat)
			idx++
		}

		if i > 1 {
			LevelQ -= nbModuliPerRescale
		}
	}

	return &DFTMatrix{DFTMatrixLiteral: d, Matrices: matrices}, nil
}

// CoeffsToSlotsNew applies the homomorphic encoding and returns the result on new ciphertexts.
// Homomorphically encodes a complex vector vReal + i*vImag.
// Given n = current number of slots and N/2 max number of slots (half the ring degree):
// If the packing is sparse (n < N/2), then returns ctReal = Ecd(vReal || vImag) and ctImag = nil.
// If the packing is dense (n == N/2), then returns ctReal = Ecd(vReal) and ctImag = Ecd(vImag).
func (eval *DFTEvaluator) CoeffsToSlotsNew(ctIn *rlwe.Ciphertext, ctsMatrices *DFTMatrix, buf rlwe.HoistingBuffer) (ctReal, ctImag *rlwe.Ciphertext, err error) {
	ctReal = NewCiphertext(eval.parameters, 1, ctsMatrices.LevelQ)

	if ctsMatrices.LogSlots == eval.parameters.LogMaxSlots() {
		ctImag = NewCiphertext(eval.parameters, 1, ctsMatrices.LevelQ)
	}

	return ctReal, ctImag, eval.CoeffsToSlots(ctIn, ctsMatrices, buf, ctReal, ctImag)
}

// CoeffsToSlots applies the homomorphic encoding and returns the results on the provided ciphertexts.
// Homomorphically encodes a complex vector vReal + i*vImag of size n on a real vector of size 2n.
// If the packing is sparse (n < N/2), then returns ctReal = Ecd(vReal || vImag) and ctImag = nil.
// If the packing is dense (n == N/2), then returns ctReal = Ecd(vReal) and ctImag = Ecd(vImag).
func (eval *DFTEvaluator) CoeffsToSlots(ctIn *rlwe.Ciphertext, ctsMatrices *DFTMatrix, buf rlwe.HoistingBuffer, ctReal, ctImag *rlwe.Ciphertext) (err error) {
	// fmt.Println("coeffs to slots")
	if ctsMatrices.Format == RepackImagAsReal || ctsMatrices.Format == SplitRealAndImag {
		zV := ctIn.Clone()

		// lenMat := len(ctsMatrices.Matrices)
		// fmt.Println("evaluate")
		if err = eval.Evaluate(ctIn, ctsMatrices, buf, zV); err != nil {
			return fmt.Errorf("eval.dft: %w", err)
		}

		if err = eval.Conjugate(zV, ctReal); err != nil {
			return fmt.Errorf("eval.Conjugate: %w", err)
		}

		var tmp *rlwe.Ciphertext
		if ctImag != nil {
			tmp = ctImag
		} else {
			tmp, err = rlwe.NewCiphertextAtLevelFromPoly(ctReal.Level(), -1, eval.GetBuffCt().Q[:2], nil)

			// This error cannot happen unless the user improperly tempered the evaluators
			// buffer. If it were to happen in that case, there is no way to recover from
			// it, hence the panic.
			if err != nil {
				panic(err)
			}

			tmp.IsNTT = true
		}

		// Imag part
		if err = eval.Sub(zV, ctReal, tmp); err != nil {
			return fmt.Errorf("eval.Sub: %w", err)
		}

		if err = eval.Mul(tmp, -1i, tmp); err != nil {
			return fmt.Errorf("eval.Mul: %w", err)
		}

		// Real part
		if err = eval.Add(ctReal, zV, ctReal); err != nil {
			return fmt.Errorf("eval.Add: %w", err)
		}

		// If repacking, then ct0 and ct1 right n/2 slots are zero.
		if ctsMatrices.Format == RepackImagAsReal && ctsMatrices.LogSlots < eval.parameters.LogMaxSlots() {
			// fmt.Println("repacking imag as real")
			if err = eval.Rotate(tmp, 1<<ctIn.LogDimensions.Cols, tmp); err != nil {
				return fmt.Errorf("eval.Rotate: %w", err)
			}

			if err = eval.Add(ctReal, tmp, ctReal); err != nil {
				return fmt.Errorf("eval.Add: %w", err)
			}
		}

		zV = nil

	} else {
		if err = eval.Evaluate(ctIn, ctsMatrices, buf, ctReal); err != nil {
			return fmt.Errorf("eval.Evaluate: %w", err)
		}
	}

	return
}

// SlotsToCoeffsNew applies the homomorphic decoding and returns the result on a new ciphertext.
// Homomorphically decodes a real vector of size 2n on a complex vector vReal + i*vImag of size n.
// If the packing is sparse (n < N/2) then ctReal = Ecd(vReal || vImag) and ctImag = nil.
// If the packing is dense (n == N/2), then ctReal = Ecd(vReal) and ctImag = Ecd(vImag).
func (eval *DFTEvaluator) SlotsToCoeffsNew(ctReal, ctImag *rlwe.Ciphertext, stcMatrices *DFTMatrix, buf rlwe.HoistingBuffer) (opOut *rlwe.Ciphertext, err error) {

	if ctReal.Level() < stcMatrices.LevelQ || (ctImag != nil && ctImag.Level() < stcMatrices.LevelQ) {
		return nil, fmt.Errorf("ctReal.Level() or ctImag.Level() < DFTMatrix.LevelQ")
	}

	opOut = NewCiphertext(eval.parameters, 1, stcMatrices.LevelQ)
	return opOut, eval.SlotsToCoeffs(ctReal, ctImag, stcMatrices, buf, opOut)

}

// SlotsToCoeffs applies the homomorphic decoding and returns the result on the provided ciphertext.
// Homomorphically decodes a real vector of size 2n on a complex vector vReal + i*vImag of size n.
// If the packing is sparse (n < N/2) then ctReal = Ecd(vReal || vImag) and ctImag = nil.
// If the packing is dense (n == N/2), then ctReal = Ecd(vReal) and ctImag = Ecd(vImag).
func (eval *DFTEvaluator) SlotsToCoeffs(ctReal, ctImag *rlwe.Ciphertext, stcMatrices *DFTMatrix, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {
	// If full packing, the repacking can be done directly using ct0 and ct1.
	if ctImag != nil {

		if err = eval.Mul(ctImag, 1i, opOut); err != nil {
			return fmt.Errorf("eval.Mul: %w", err)
		}

		if err = eval.Add(opOut, ctReal, opOut); err != nil {
			return fmt.Errorf("eval.Add: %w", err)
		}

		if err = eval.Evaluate(opOut, stcMatrices, buf, opOut); err != nil {
			return fmt.Errorf("eval.Evaluate: %w", err)
		}
	} else {
		if err = eval.Evaluate(ctReal, stcMatrices, buf, opOut); err != nil {
			return fmt.Errorf("eval.Evaluate: %w", err)
		}
	}

	return
}

// Evaluate evaluates the homomorphic DFT/IDFT.
func (eval *DFTEvaluator) Evaluate(ctIn *rlwe.Ciphertext, dft *DFTMatrix, buf rlwe.HoistingBuffer, opOut *rlwe.Ciphertext) (err error) {

	inputLogSlots := ctIn.LogDimensions

	var idx int

	lenMat := len(dft.Levels)
	logRank := eval.parameters.LogMaxSlots() - inputLogSlots.Cols
	logN := eval.parameters.LogN()
	if logRank > 0 && dft.TBSGS {
		// sparse packing with adpative subsum
		// before each linear transformation, perform necessary adaptive subsum to clean the coefficients
		// at the last of linear transformation, perform the complete subsum.
		// If the linear transformation is for StC, the input is already sparsely packed, therefore the first subsum can be skipped

		// this flag will be used to determine if the input is already sparsely packed
		isStCSparsed := dft.Type == HomomorphicDecode
		StCMaximumTinyStep := 0

		for i, Levels := range dft.Levels {
			for range Levels {
				// the additional two matrices would not be subsum for CtS
				if idx == 0 {
					if dft.AggregatedFirstLayer {
						// LCR+AKS ([56]): the key-switch is aggregated with the full auxiliary
						// modulus P and folds the rescaling by q_L into the key, so the first
						// layer neither consumes a level nor changes the scale.
						if err = eval.LinearTransformationEvaluator.EvaluateLevelConserved(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateLevelConserved (LCR+AKS first layer): %w", err)
						}
						idx++
						continue
					}
					if dft.OverModRaise {
						if err = eval.LinearTransformationEvaluator.EvaluateOverModRaise(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateOverModRaise (first layer): %w", err)
						}
						idx++
						continue
					}
					// GHS key-switching for the first matrix, only CtS can be CompactAKS
					if dft.CompactAKS {
						if dft.LevelQ == eval.parameters.RingQ().Level() {
							if err = eval.LinearTransformationEvaluator.EvaluateGHS(ctIn, dft.Matrices[idx], buf, eval.CompactAKSEvks, opOut); err != nil {
								return fmt.Errorf("eval.EvaluateCompactAKS (first matrix): %w", err)
							}
						} else {
							if err = eval.LinearTransformationEvaluator.EvaluateCompactAKS(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
								return fmt.Errorf("eval.EvaluateCompactAKS (first matrix): %w", err)
							}
						}

					} else if dft.AggregatedFirstLayer {
						if err = eval.LinearTransformationEvaluator.EvaluateCompactAKS(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateAggregatedHybridKeySwitching (first layer): %w", err)
						}

					} else if dft.OverModRaise {
						if err = eval.LinearTransformationEvaluator.EvaluateOverModRaise(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateOverModRaise (first matrix): %w", err)
						}

					} else if dft.AggregatedFirstLayer {
						if err = eval.LinearTransformationEvaluator.EvaluateCompactAKS(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateAggregatedHybridKeySwitching (first matrix): %w", err)
						}

					} else if dft.OverModRaise {
						if err = eval.LinearTransformationEvaluator.EvaluateOverModRaise(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateOverModRaise (first matrix): %w", err)
						}

					} else if dft.Matrices[idx].BabyStep > 0 {
						if dft.Type == HomomorphicDecode {
							StCMaximumTinyStep = max(StCMaximumTinyStep, dft.Matrices[idx].TinyStep)
						}

						// T-BSGS, adaptive subsum
						if !isStCSparsed {
							logTinyStep := int(math.Ceil(math.Log2(float64(dft.Matrices[idx].TinyStep))))
							// if err = eval.TraceEvaluator.SubringTrace(ctIn, inputLogSlots.Cols, inputLogSlots.Cols+logTinyStep, opOut); err != nil {
							// 	return fmt.Errorf("eval.Trace: %w", err)
							// }
							if dft.TraceHoisting {
								if err = he.AdpativeSubsum(ctIn, eval.EvaluatorForLinearTransformation, inputLogSlots.Cols, inputLogSlots.Cols+logTinyStep+1, buf, opOut); err != nil {
									return fmt.Errorf("eval.LinearTransformationEvaluator.AdpativeSubsum: %w", err)
								}
							} else {
								if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, inputLogSlots.Cols+logTinyStep+1, opOut); err != nil {
									return fmt.Errorf("eval.TraceEvaluator.SubringTrace: %w", err)
								}
							}
							isFirstStCOrLastCtS := dft.Type == HomomorphicDecode
							if err = eval.LinearTransformationEvaluator.EvaluateWithTBSGS(eval.Monomials, opOut, dft.Matrices[idx], buf, isFirstStCOrLastCtS, opOut); err != nil {
								return fmt.Errorf("eval.LinearTransformationEvaluator.EvaluateWithTBSGS: %w", err)
							}
						} else {
							isStCSparsed = false
							isFirstStCOrLastCtS := dft.Type == HomomorphicDecode
							if err = eval.LinearTransformationEvaluator.EvaluateWithTBSGS(eval.Monomials, ctIn, dft.Matrices[idx], buf, isFirstStCOrLastCtS, opOut); err != nil {
								return fmt.Errorf("eval.LinearTransformationEvaluator.EvaluateWithTBSGS: %w", err)
							}
						}

						// if err = eval.LinearTransformationEvaluator.Evaluate(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
						// 	return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						// }
						// if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, logN-1-dft.TinyStepLogGap, opOut); err != nil {
						// 	return fmt.Errorf("eval.Trace: %w", err)
						// }
						// for
					} else if dft.AggregatedFirstLayer {
						if err = eval.LinearTransformationEvaluator.EvaluateCompactAKS(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateAggregatedHybridKeySwitching (first matrix): %w", err)
						}
					} else if dft.OverModRaise {
						if err = eval.LinearTransformationEvaluator.EvaluateOverModRaise(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateOverModRaise (first matrix): %w", err)
						}
					} else {
						if err = eval.LinearTransformationEvaluator.Evaluate(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					}
				} else if idx == 1 && dft.CompactAKS && dft.LevelQ == eval.parameters.MaxLevelQ() {
					// Hybrid Switching for the second matrix
					if dft.AggregatedSecondLevel {
						// fmt.Println("aggregated second level")
						if err = eval.LinearTransformationEvaluator.EvaluateAggregatedHybridKeySwitching(opOut, dft.Matrices[idx], buf, eval.AggregatedGaloisKeys, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					} else {
						// fmt.Println("Rescale matrix first")
						if err = eval.LinearTransformationEvaluator.EvaluateRescaleMatrixFirst(opOut, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					}

					// if err = eval.TraceEvaluator.Trace(opOut, inputLogSlots.Cols, opOut); err != nil {
					// 	return fmt.Errorf("eval.Trace: %w", err)
					// }

					// if err = he.AdpativeSubsum(opOut, eval.EvaluatorForLinearTransformation, inputLogSlots.Cols, logN, buf, opOut); err != nil {
					// 	return fmt.Errorf("eval.LinearTransformationEvaluator.AdpativeSubsum: %w", err)
					// }
				} else {
					if dft.Matrices[idx].BabyStep > 0 {

						if dft.Type == HomomorphicDecode {
							StCMaximumTinyStep = max(StCMaximumTinyStep, dft.Matrices[idx].TinyStep)
						}

						if !isStCSparsed {
							logTinyStep := int(math.Ceil(math.Log2(float64(dft.Matrices[idx].TinyStep))))
							isLastCtS := dft.Type == HomomorphicEncode && i == lenMat-1
							// if isLastCtS {
							// 	logTinyStep++
							// }
							if dft.TraceHoisting {
								if err = he.AdpativeSubsum(opOut, eval.EvaluatorForLinearTransformation, inputLogSlots.Cols, inputLogSlots.Cols+logTinyStep+1, buf, opOut); err != nil {
									return fmt.Errorf("eval.LinearTransformationEvaluator.AdpativeSubsum: %w", err)
								}
							} else {
								if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, inputLogSlots.Cols+logTinyStep+1, opOut); err != nil {
									return fmt.Errorf("eval.TraceEvaluator.SubringTrace: %w", err)
								}
							}
							if isLastCtS {
								if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols+logTinyStep, inputLogSlots.Cols+logTinyStep+2, opOut); err != nil {
									return fmt.Errorf("eval.Trace: %w", err)
								}
							}

						} else {
							isStCSparsed = false
						}

						isFirstStCOrLastCtS := dft.Type == HomomorphicEncode && i == lenMat-1
						if err = eval.LinearTransformationEvaluator.EvaluateWithTBSGS(eval.Monomials, opOut, dft.Matrices[idx], buf, isFirstStCOrLastCtS, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.EvaluateWithTBSGS: %w", err)
						}
						// if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, inputLogSlots.Cols+1, opOut); err != nil {
						// 	return fmt.Errorf("eval.Trace: %w", err)
						// }

						// this should be optimized to subring trace w.r.t. tiny step
						// if isFirstStCOrLastCtS {
						// 	if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols+1, logN-1-dft.TinyStepLogGap, opOut); err != nil {
						// 		return fmt.Errorf("eval.Trace: %w", err)
						// 	}
						// } else {
						// 	if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, logN-1-dft.TinyStepLogGap, opOut); err != nil {
						// 		return fmt.Errorf("eval.Trace: %w", err)
						// 	}
						// }

					} else {
						if i+1 == lenMat {
							if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, inputLogSlots.Cols+1, opOut); err != nil {
								return fmt.Errorf("eval.TraceEvaluator.SubringTrace: %w", err)
							}
						}
						if err = eval.LinearTransformationEvaluator.Evaluate(opOut, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					}
				}

				// if idx == min(2, len(dft.Levels)-2) && dft.CompactAKS && dft.Type == HomomorphicEncode && eval.TraceEvaluator != nil {
				// 	// evaluate trace at the second matrix evaluation
				// 	// for spare enough slots for combining real and imag parts
				// 	if err = eval.TraceEvaluator.Trace(opOut, inputLogSlots.Cols, opOut); err != nil {
				// 		return fmt.Errorf("eval.Trace: %w", err)
				// 	}
				// }
				idx++
			}
			// fmt.Println("DFT evaluation time for level", i, ":", time.Since(t))

			if i == 0 && (dft.CompactAKS || dft.OverModRaise || dft.AggregatedFirstLayer) {
				continue
			}
			if i == 1 && dft.CompactAKS && dft.LevelQ == eval.parameters.MaxLevelQ() {
				// fmt.Println("rescale skip i = 1")
				continue
			}
			if err = eval.Rescale(opOut, opOut); err != nil {
				return fmt.Errorf("eval.Rescale: %w", err)
			}
		}

		if dft.Type == HomomorphicEncode {
			if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols+1, logN-1-dft.TinyStepLogGap, opOut); err != nil {
				return fmt.Errorf("eval.Trace: %w", err)
			}
		} else {
			logTinyStep := int(math.Ceil(math.Log2(float64(StCMaximumTinyStep))))

			if dft.TraceHoisting {
				if err = he.AdpativeSubsum(opOut, eval.EvaluatorForLinearTransformation, logN-logTinyStep, logN-dft.TinyStepLogGap, buf, opOut); err != nil {
					return fmt.Errorf("eval.LinearTransformationEvaluator.AdpativeSubsum: %w", err)
				}
			} else {
				if err = eval.TraceEvaluator.SubringTrace(opOut, logN-logTinyStep, logN-dft.TinyStepLogGap, opOut); err != nil {
					return fmt.Errorf("eval.Trace: %w", err)
				}
			}
			// if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, logN-1-dft.TinyStepLogGap, opOut); err != nil {
			// 	return fmt.Errorf("eval.Trace: %w", err)
			// }
		}
	} else {
		if !dft.CompactAKS && dft.Type == HomomorphicEncode {
			if err = eval.TraceEvaluator.Trace(ctIn, inputLogSlots.Cols, ctIn); err != nil {
				return fmt.Errorf("eval.Trace: %w", err)
			}

		}

		// Sequentially multiplies w with the provided dft matrices.
		for i, Levels := range dft.Levels {
			// t := time.Now()

			// delayed trace
			if dft.CompactAKS && dft.Type == HomomorphicEncode && i+1 == lenMat && inputLogSlots.Cols < eval.parameters.LogMaxSlots() && eval.TraceEvaluator != nil {
				// for spare enough slots for combining real and imag parts
				if err = eval.TraceEvaluator.SubringTrace(opOut, inputLogSlots.Cols, inputLogSlots.Cols+1, opOut); err != nil {
					return fmt.Errorf("eval.Trace: %w", err)
				}
			}

			for range Levels {
				if idx == 0 {
					if dft.AggregatedFirstLayer {
						// LCR+AKS ([56]): the rescaling by q_L is folded into the key, so the
						// first layer neither consumes a level nor changes the scale.
						if err = eval.LinearTransformationEvaluator.EvaluateLevelConserved(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateLevelConserved (LCR+AKS first layer): %w", err)
						}
						idx++
						continue
					}
					if dft.OverModRaise {
						if err = eval.LinearTransformationEvaluator.EvaluateOverModRaise(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.EvaluateOverModRaise (first layer): %w", err)
						}
						idx++
						continue
					}
					// GHS key-switching for the first matrix
					if dft.CompactAKS {
						// fmt.Println("size:", len(dft.Matrices[idx].Vec))
						if dft.LevelQ == eval.parameters.RingQ().Level() {
							if err = eval.LinearTransformationEvaluator.EvaluateGHS(ctIn, dft.Matrices[idx], buf, eval.CompactAKSEvks, opOut); err != nil {
								return fmt.Errorf("eval.EvaluateCompactAKS (first matrix): %w", err)
							}
						} else {
							// fmt.Println("bypass")
							if err = eval.LinearTransformationEvaluator.EvaluateCompactAKS(ctIn, dft.Matrices[idx], buf, eval.AggregatedCtSBypassKeys, opOut); err != nil {
								return fmt.Errorf("eval.EvaluateCompactAKS (first matrix): %w", err)
							}
						}

					} else {
						if err = eval.LinearTransformationEvaluator.Evaluate(ctIn, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					}
				} else if idx == 1 && dft.CompactAKS && dft.LevelQ == eval.parameters.MaxLevelQ() {
					// Hybrid Switching for the second matrix
					// if dft.CompactAKS && dft.LevelQ == eval.parameters.MaxLevelQ() {
					if dft.AggregatedSecondLevel {
						if err = eval.LinearTransformationEvaluator.EvaluateAggregatedHybridKeySwitching(opOut, dft.Matrices[idx], buf, eval.AggregatedGaloisKeys, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					} else {
						if err = eval.LinearTransformationEvaluator.EvaluateRescaleMatrixFirst(opOut, dft.Matrices[idx], buf, opOut); err != nil {
							return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
						}
					}
					// } else {
					// 	if err = eval.LinearTransformationEvaluator.Evaluate(opOut, dft.Matrices[idx], buf, opOut); err != nil {
					// 		return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
					// 	}
					// }
				} else {
					if err = eval.LinearTransformationEvaluator.Evaluate(opOut, dft.Matrices[idx], buf, opOut); err != nil {
						return fmt.Errorf("eval.LinearTransformationEvaluator.Evaluate: %w", err)
					}
				}

				idx++
			}

			// fmt.Println("DFT evaluation time for level", i, ":", time.Since(t))
			if i == 0 && dft.CompactAKS {
				continue
			}
			if i == 1 && dft.CompactAKS && dft.LevelQ == eval.parameters.MaxLevelQ() {
				// fmt.Println("rescale skip i = 1")
				continue
			}
			if err = eval.Rescale(opOut, opOut); err != nil {
				return fmt.Errorf("eval.Rescale: %w", err)
			}
		}

		// nullize the rest slots
		if dft.CompactAKS && dft.Type == HomomorphicEncode && inputLogSlots.Cols+1 < eval.parameters.LogMaxSlots() && eval.TraceEvaluator != nil {
			if err = eval.TraceEvaluator.Trace(opOut, inputLogSlots.Cols+1, opOut); err != nil {
				return fmt.Errorf("eval.Trace: %w", err)
			}
		}
	}

	// Encoding matrices are a special case of `fractal` linear transform
	// that doesn't change the underlying plaintext polynomial Y = X^{N/n}
	// of the input ciphertext.
	opOut.LogDimensions = inputLogSlots

	return
}

func fftPlainVec(logN, dslots int, roots []bignum.Complex, pow5 []int) (a, b, c [][]bignum.Complex) {

	var N, m, index, tt, gap, k, mask, idx1, idx2 int

	N = 1 << logN

	a = make([][]bignum.Complex, logN)
	b = make([][]bignum.Complex, logN)
	c = make([][]bignum.Complex, logN)

	var size int
	if 2*N == dslots {
		size = 2
	} else {
		size = 1
	}

	prec := roots[0].Prec()

	index = 0
	for m = 2; m <= N; m <<= 1 {

		aM := make([]bignum.Complex, dslots)
		bM := make([]bignum.Complex, dslots)
		cM := make([]bignum.Complex, dslots)

		for i := range dslots {
			aM[i].SetPrec(prec)
			bM[i].SetPrec(prec)
			cM[i].SetPrec(prec)
		}

		tt = m >> 1

		for i := 0; i < N; i += m {

			gap = N / m
			mask = (m << 2) - 1

			for j := 0; j < m>>1; j++ {

				k = (pow5[j] & mask) * gap

				idx1 = i + j
				idx2 = i + j + tt

				for u := 0; u < size; u++ {
					aM[idx1+u*N].Set(&roots[0])
					aM[idx2+u*N].Neg(&roots[k])
					bM[idx1+u*N].Set(&roots[k])
					cM[idx2+u*N].Set(&roots[0])
				}
			}
		}

		a[index] = aM
		b[index] = bM
		c[index] = cM

		index++
	}

	return
}

func ifftPlainVec(logN, dslots int, roots []bignum.Complex, pow5 []int) (a, b, c [][]bignum.Complex) {

	var N, m, index, tt, gap, k, mask, idx1, idx2 int

	N = 1 << logN

	a = make([][]bignum.Complex, logN)
	b = make([][]bignum.Complex, logN)
	c = make([][]bignum.Complex, logN)

	var size int
	if 2*N == dslots {
		size = 2
	} else {
		size = 1
	}

	prec := roots[0].Prec()

	index = 0
	for m = N; m >= 2; m >>= 1 {

		aM := make([]bignum.Complex, dslots)
		bM := make([]bignum.Complex, dslots)
		cM := make([]bignum.Complex, dslots)

		for i := range dslots {
			aM[i].SetPrec(prec)
			bM[i].SetPrec(prec)
			cM[i].SetPrec(prec)
		}

		tt = m >> 1

		for i := 0; i < N; i += m {

			gap = N / m
			mask = (m << 2) - 1

			for j := 0; j < m>>1; j++ {

				k = ((m << 2) - (pow5[j] & mask)) * gap

				idx1 = i + j
				idx2 = i + j + tt

				for u := 0; u < size; u++ {
					aM[idx1+u*N].Set(&roots[0])
					aM[idx2+u*N].Neg(&roots[k])
					bM[idx1+u*N].Set(&roots[0])
					cM[idx2+u*N].Set(&roots[k])
				}
			}
		}

		a[index] = aM
		b[index] = bM
		c[index] = cM

		index++
	}

	return
}

func addMatrixRotToList(pVec map[int]bool, rotations []int, N1, slots int, repack bool) []int {

	m := map[int]bool{}

	if len(pVec) < 3 {
		for j := range pVec {
			m[j] = true
		}
	} else {
		var index int
		for j := range pVec {

			index = (j / N1) * N1

			if repack {
				// Sparse repacking, occurring during the first DFT matrix of the CoeffsToSlots.
				index &= (2*slots - 1)
			} else {
				// Other cases
				index &= (slots - 1)
			}

			m[index] = true
			m[j%N1] = true
		}
	}

	delete(m, 0)

	return append(rotations, slices.Sorted(maps.Keys(m))...)
}

func addMatrixRotToListWithTinyStep(pVec map[int]bool, rotations []int, N1, N2, slots int, repack bool) []int {

	if N2 == 0 {
		return addMatrixRotToList(pVec, rotations, N1, slots, repack)
	}

	m := map[int]bool{}

	if len(pVec) < 3 {
		for j := range pVec {
			m[j] = true
		}
	} else {
		var index int
		for j := range pVec {

			index = (j / N1) * N1

			if repack {
				// Sparse repacking, occurring during the first DFT matrix of the CoeffsToSlots.
				index &= (2*slots - 1)
			} else {
				// Other cases
				index &= (slots - 1)
			}

			m[index] = true
			index = j % N1
			m[index/N2*N2] = true
			// m[j%N1] = true
			m[index%N2] = true
		}
	}

	delete(m, 0)

	return append(rotations, slices.Sorted(maps.Keys(m))...)
}

func (d DFTMatrixLiteral) computeBootstrappingDFTIndexMap(logN int) (rotationMap []map[int]bool) {

	logSlots := d.LogSlots
	ltType := d.Type
	repacki2r := d.Format == RepackImagAsReal
	bitreversed := d.BitReversed
	maxDepth := d.Depth(false)

	var level, depth, nextLevel int

	level = logSlots

	rotationMap = make([]map[int]bool, maxDepth)

	// We compute the chain of merge in order or reverse order depending if its DFT or InvDFT because
	// the way the levels are collapsed has an impact on the total number of rotations and keys to be
	// stored. Ex. instead of using 255 + 64 plaintext vectors, we can use 127 + 128 plaintext vectors
	// by reversing the order of the merging.
	merge := make([]int, maxDepth)
	if d.MergeIndex != nil {
		merge = d.MergeIndex
	} else {
		for i := 0; i < maxDepth; i++ {

			depth = int(math.Ceil(float64(level) / float64(maxDepth-i)))

			if ltType == HomomorphicEncode {
				merge[i] = depth
				// if logSlots >= 14 {
				// 	if i == 0 {
				// 		merge[i]++
				// 	} else if i == 1 {
				// 		merge[i]--
				// 	}
				// }

				// fmt.Println("depth:", depth, "i:", i, "merge[i]:", merge[i])
			} else {
				merge[len(merge)-i-1] = depth

			}

			level -= depth
		}
	}

	fmt.Println("merge:", merge)

	level = logSlots
	for i := 0; i < maxDepth; i++ {

		if logSlots < logN-1 && ltType == HomomorphicDecode && i == 0 && repacki2r {

			// Special initial matrix for the repacking before Decode
			rotationMap[i] = genWfftRepackIndexMap(logSlots, level)

			// Merges this special initial matrix with the first layer of Decode DFT
			rotationMap[i] = nextLevelfftIndexMap(rotationMap[i], logSlots, 2<<logSlots, level, ltType, bitreversed)

			// Continues the merging with the next layers if the total depth requires it.
			nextLevel = level - 1
			for j := 0; j < merge[i]-1; j++ {
				rotationMap[i] = nextLevelfftIndexMap(rotationMap[i], logSlots, 2<<logSlots, nextLevel, ltType, bitreversed)
				nextLevel--
			}

		} else {

			// First layer of the i-th level of the DFT
			rotationMap[i] = genWfftIndexMap(logSlots, level, ltType, bitreversed)

			// Merges the layer with the next levels of the DFT if the total depth requires it.
			nextLevel = level - 1
			for j := 0; j < merge[i]-1; j++ {
				rotationMap[i] = nextLevelfftIndexMap(rotationMap[i], logSlots, 1<<logSlots, nextLevel, ltType, bitreversed)
				nextLevel--
			}
		}

		level -= merge[i]
	}

	return
}

func (d DFTMatrixLiteral) ComputeMergeIndex() (mergeIndex []int) {
	maxDepth := d.Depth(false)
	logSlots := d.LogSlots
	ltType := d.Type

	merge := make([]int, maxDepth)
	for i := 0; i < maxDepth; i++ {
		depth := int(math.Ceil(float64(logSlots) / float64(maxDepth-i)))
		if ltType == HomomorphicEncode {
			merge[i] = depth
		} else {
			merge[len(merge)-i-1] = depth
		}
		logSlots -= depth
	}

	return merge
}

func genWfftIndexMap(logL, level int, ltType DFTType, bitreversed bool) (vectors map[int]bool) {

	var rot int

	if ltType == HomomorphicEncode && !bitreversed || ltType == HomomorphicDecode && bitreversed {
		rot = 1 << (level - 1)
	} else {
		rot = 1 << (logL - level)
	}

	vectors = make(map[int]bool)
	vectors[0] = true
	vectors[rot] = true
	vectors[(1<<logL)-rot] = true
	return
}

func genWfftRepackIndexMap(logL, level int) (vectors map[int]bool) {
	vectors = make(map[int]bool)
	vectors[0] = true
	vectors[(1 << logL)] = true
	return
}

func nextLevelfftIndexMap(vec map[int]bool, logL, N, nextLevel int, ltType DFTType, bitreversed bool) (newVec map[int]bool) {

	var rot int

	newVec = make(map[int]bool)

	if ltType == HomomorphicEncode && !bitreversed || ltType == HomomorphicDecode && bitreversed {
		rot = (1 << (nextLevel - 1)) & (N - 1)
	} else {
		rot = (1 << (logL - nextLevel)) & (N - 1)
	}

	for i := range vec {
		newVec[i] = true
		newVec[(i+rot)&(N-1)] = true
		newVec[(i-rot)&(N-1)] = true
	}

	return
}

// GenMatrices returns the ordered list of factors of the non-zero diagonals of the IDFT (encoding) or DFT (decoding) matrix.
func (d DFTMatrixLiteral) GenMatrices(LogN int, prec uint) (plainVector []he.Diagonals[bignum.Complex]) {

	logSlots := d.LogSlots
	slots := 1 << logSlots
	maxDepth := d.Depth(false)
	ltType := d.Type
	bitreversed := d.BitReversed
	imagRepack := d.Format == RepackImagAsReal

	logdSlots := logSlots
	if logdSlots < LogN-1 && imagRepack {
		logdSlots++
	}

	roots := GetRootsBigComplex(slots<<2, prec)
	pow5 := make([]int, (slots<<1)+1)
	pow5[0] = 1
	for i := 1; i < (slots<<1)+1; i++ {
		pow5[i] = pow5[i-1] * 5
		pow5[i] &= (slots << 2) - 1
	}

	var fftLevel, depth, nextfftLevel int

	fftLevel = logSlots

	var a, b, c [][]bignum.Complex
	if ltType == HomomorphicEncode {
		a, b, c = ifftPlainVec(logSlots, 1<<logdSlots, roots, pow5)
	} else {
		a, b, c = fftPlainVec(logSlots, 1<<logdSlots, roots, pow5)
	}

	plainVector = make([]he.Diagonals[bignum.Complex], maxDepth)

	// We compute the chain of merge in order or reverse order depending if its DFT or InvDFT because
	// the way the levels are collapsed has an impact on the total number of rotations and keys to be
	// stored. Ex. instead of using 255 + 64 plaintext vectors, we can use 127 + 128 plaintext vectors
	// by reversing the order of the merging.
	merge := make([]int, maxDepth)
	if d.MergeIndex != nil {
		merge = d.MergeIndex
	} else {
		for i := 0; i < maxDepth; i++ {

			depth = int(math.Ceil(float64(fftLevel) / float64(maxDepth-i)))

			if ltType == HomomorphicEncode {
				merge[i] = depth
				// if logSlots >= 14 {
				// 	if i == 0 {
				// 		merge[i]++
				// 	} else if i == 1 {
				// 		merge[i]--
				// 	}
				// }

				// fmt.Println("depth:", depth, "i:", i, "merge[i]:", merge[i])
			} else {
				merge[len(merge)-i-1] = depth
			}

			fftLevel -= depth
		}
	}

	sumMerge := 0
	for _, m := range merge {
		sumMerge += m
	}
	if sumMerge != logSlots {
		panic(fmt.Errorf("invalid merge index: sum(merge) != logSlots: %d != %d", sumMerge, logSlots))
	}

	fftLevel = logSlots
	for i := 0; i < maxDepth; i++ {
		if logSlots != logdSlots && ltType == HomomorphicDecode && i == 0 && imagRepack {

			// Special initial matrix for the repacking before DFT
			plainVector[i] = genRepackMatrix(logSlots, prec, bitreversed)

			// Merges this special initial matrix with the first layer of DFT
			plainVector[i] = multiplyFFTMatrixWithNextFFTLevel(plainVector[i], logSlots, 2*slots, fftLevel, a[logSlots-fftLevel], b[logSlots-fftLevel], c[logSlots-fftLevel], ltType, bitreversed)

			// Continues the merging with the next layers if the total depth requires it.
			nextfftLevel = fftLevel - 1
			for j := 0; j < merge[i]-1; j++ {
				plainVector[i] = multiplyFFTMatrixWithNextFFTLevel(plainVector[i], logSlots, 2*slots, nextfftLevel, a[logSlots-nextfftLevel], b[logSlots-nextfftLevel], c[logSlots-nextfftLevel], ltType, bitreversed)
				nextfftLevel--
			}
		} else {
			// First layer of the i-th level of the DFT
			plainVector[i] = genFFTDiagMatrix(logSlots, fftLevel, a[logSlots-fftLevel], b[logSlots-fftLevel], c[logSlots-fftLevel], ltType, bitreversed)

			// Merges the layer with the next levels of the DFT if the total depth requires it.
			nextfftLevel = fftLevel - 1
			for j := 0; j < merge[i]-1; j++ {
				plainVector[i] = multiplyFFTMatrixWithNextFFTLevel(plainVector[i], logSlots, slots, nextfftLevel, a[logSlots-nextfftLevel], b[logSlots-nextfftLevel], c[logSlots-nextfftLevel], ltType, bitreversed)
				nextfftLevel--
			}
		}

		fftLevel -= merge[i]
	}

	// Repacking after the IDFT (we multiply the last matrix with the vector [1, 1, ..., 1, 1, 0, 0, ..., 0, 0]).
	if logSlots != logdSlots && ltType == HomomorphicEncode && imagRepack {
		for j := range plainVector[maxDepth-1] {
			v := plainVector[maxDepth-1][j]
			for x := 0; x < slots; x++ {
				v[x+slots][0].SetUint64(0)
				v[x+slots][1].SetUint64(0)
			}
		}
	}

	scaling := new(big.Float).SetPrec(prec)
	if d.Scaling == nil {
		scaling.SetFloat64(1)
	} else {
		scaling.Set(d.Scaling)
	}

	// If DFT matrix, rescale by 1/N
	if ltType == HomomorphicEncode {
		// Real/Imag extraction 1/2 factor
		if d.Format == RepackImagAsReal || d.Format == SplitRealAndImag {
			scaling.Quo(scaling, new(big.Float).SetFloat64(float64(2*slots)))
		} else {
			scaling.Quo(scaling, new(big.Float).SetFloat64(float64(slots)))
		}
	}

	// Spreads the scale across the matrices
	scaling = bignum.Pow(scaling, new(big.Float).Quo(new(big.Float).SetPrec(prec).SetFloat64(1), new(big.Float).SetPrec(prec).SetFloat64(float64(d.Depth(false)))))

	for j := range plainVector {
		for x := range plainVector[j] {
			v := plainVector[j][x]
			for i := range v {
				v[i][0].Mul(&v[i][0], scaling)
				v[i][1].Mul(&v[i][1], scaling)
			}
		}
	}

	return
}

func genFFTDiagMatrix(logL, fftLevel int, a, b, c []bignum.Complex, ltType DFTType, bitreversed bool) (vectors map[int][]bignum.Complex) {

	var rot int

	if ltType == HomomorphicEncode && !bitreversed || ltType == HomomorphicDecode && bitreversed {
		rot = 1 << (fftLevel - 1)
	} else {
		rot = 1 << (logL - fftLevel)
	}

	vectors = make(map[int][]bignum.Complex)

	if bitreversed {
		utils.BitReverseInPlaceSlice(a, 1<<logL)
		utils.BitReverseInPlaceSlice(b, 1<<logL)
		utils.BitReverseInPlaceSlice(c, 1<<logL)

		if len(a) > 1<<logL {
			utils.BitReverseInPlaceSlice(a[1<<logL:], 1<<logL)
			utils.BitReverseInPlaceSlice(b[1<<logL:], 1<<logL)
			utils.BitReverseInPlaceSlice(c[1<<logL:], 1<<logL)
		}
	}

	addToDiagMatrix(vectors, 0, a)
	addToDiagMatrix(vectors, rot, b)
	addToDiagMatrix(vectors, (1<<logL)-rot, c)

	return
}

func genRepackMatrix(logL int, prec uint, bitreversed bool) (vectors map[int][]bignum.Complex) {

	vectors = make(map[int][]bignum.Complex)

	a := make([]bignum.Complex, 2<<logL)
	b := make([]bignum.Complex, 2<<logL)

	for i := 0; i < 1<<logL; i++ {
		a[i].SetPrec(prec)
		a[i][0].SetFloat64(1)
		a[i+(1<<logL)].SetPrec(prec)
		a[i+(1<<logL)][1].SetFloat64(1)

		b[i].SetPrec(prec)
		b[i][1].SetFloat64(1)
		b[i+(1<<logL)].SetPrec(prec)
		b[i+(1<<logL)][0].SetFloat64(1)
	}

	addToDiagMatrix(vectors, 0, a)
	addToDiagMatrix(vectors, (1 << logL), b)

	return
}

func multiplyFFTMatrixWithNextFFTLevel(vec map[int][]bignum.Complex, logL, N, nextLevel int, a, b, c []bignum.Complex, ltType DFTType, bitreversed bool) (newVec map[int][]bignum.Complex) {

	var rot int

	newVec = make(map[int][]bignum.Complex)

	if ltType == HomomorphicEncode && !bitreversed || ltType == HomomorphicDecode && bitreversed {
		rot = (1 << (nextLevel - 1)) & (N - 1)
	} else {
		rot = (1 << (logL - nextLevel)) & (N - 1)
	}

	if bitreversed {
		utils.BitReverseInPlaceSlice(a, 1<<logL)
		utils.BitReverseInPlaceSlice(b, 1<<logL)
		utils.BitReverseInPlaceSlice(c, 1<<logL)

		if len(a) > 1<<logL {
			utils.BitReverseInPlaceSlice(a[1<<logL:], 1<<logL)
			utils.BitReverseInPlaceSlice(b[1<<logL:], 1<<logL)
			utils.BitReverseInPlaceSlice(c[1<<logL:], 1<<logL)
		}
	}

	for i := range vec {
		addToDiagMatrix(newVec, i, rotateAndMulNew(vec[i], 0, a))
		addToDiagMatrix(newVec, (i+rot)&(N-1), rotateAndMulNew(vec[i], rot, b))
		addToDiagMatrix(newVec, (i-rot)&(N-1), rotateAndMulNew(vec[i], -rot, c))
	}

	return
}

func addToDiagMatrix(diagMat map[int][]bignum.Complex, index int, vec []bignum.Complex) {
	if diagMat[index] == nil {
		diagMat[index] = make([]bignum.Complex, len(vec))
		for i := range vec {
			diagMat[index][i].Set(&vec[i])
		}
	} else {
		add(diagMat[index], vec, diagMat[index])
	}
}

func rotateAndMulNew(a []bignum.Complex, k int, b []bignum.Complex) (c []bignum.Complex) {
	multiplier := bignum.NewComplexMultiplier()

	c = make([]bignum.Complex, len(a))
	for i := range c {
		c[i].Set(&b[i])
	}

	mask := int(len(a) - 1)

	for i := 0; i < len(a); i++ {
		multiplier.Mul(&c[i], &a[(i+k)&mask], &c[i])
	}

	return
}

func add(a, b, c []bignum.Complex) {
	for i := 0; i < len(a); i++ {
		c[i].Add(&a[i], &b[i])
	}
}
