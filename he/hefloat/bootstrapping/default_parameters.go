package bootstrapping

import (
	"math"

	"github.com/Pro7ech/lattigo/he/hefloat"
	"github.com/Pro7ech/lattigo/ring"
	"github.com/Pro7ech/lattigo/rlwe"
)

type ParametersLiteralWithDefaultValues struct {
	LogN                                        *int                        // Default: 16
	LogP                                        []int                       // Default: 61 * max(1, floor(sqrt(#Qi)))
	Xs                                          ring.DistributionParameters // Default: ring.Ternary{H: 192}
	Xe                                          ring.DistributionParameters // Default: rlwe.DefaultXe
	LogSlots                                    *int                        // Default: LogN-1
	CoeffsToSlotsFactorizationDepthAndLogScales [][]int                     // Default: [][]int{min(4, max(LogSlots, 1)) * 56}
	SlotsToCoeffsFactorizationDepthAndLogScales [][]int                     // Default: [][]int{min(3, max(LogSlots, 1)) * 39}
	EvalModLogScale                             *int                        // Default: 60
	EphemeralSecretWeight                       *int                        // Default: 32
	IterationsParameters                        *Iterations                 // Default: nil (default starting level of 0 and 1 iteration)
	Mod1Type                                    hefloat.Mod1Type            // Default: mod1.CosDiscrete
	LogMessageRatio                             *int                        // Default: 8
	K                                           *int                        // Default: 16
	Mod1Degree                                  *int                        // Default: 30
	DoubleAngle                                 *int                        // Default: 3
	Mod1InvDegree                               *int                        // Default: 0
	CompactAKS                                  bool                        // Default: false
	AggregatedFlags                             []int                       // Default: []int{}
}

type defaultParametersLiteral struct {
	SchemeParams        hefloat.ParametersLiteral
	BootstrappingParams ParametersLiteralWithDefaultValues
}

// intPtr returns a pointer to the given int value.
func intPtr(v int) *int {
	return &v
}

// ToParametersLiteral returns the full ParametersLiteral by converting BootstrappingParams
// with default values applied.
func (d defaultParametersLiteral) ToParametersLiteral() ParametersLiteral {
	return d.BootstrappingParams.ToParametersLiteral()
}

// ToParametersLiteral converts ParametersLiteralWithDefaultValues to ParametersLiteral
// by applying default values for any unset fields.
//
// Example usage:
//
//	logN := 16
//	logSlots := 15
//	btpParams := ParametersLiteralWithDefaultValues{
//	    LogN:     &logN,
//	    LogSlots: &logSlots,
//	    // All other fields will use defaults
//	}
//	params := btpParams.ToParametersLiteral()
func (p ParametersLiteralWithDefaultValues) ToParametersLiteral() ParametersLiteral {
	// Start with defaults
	params := NewCommonParametersLiteral(false)

	// Apply provided values, using defaults if not set
	logN := 16
	if p.LogN != nil {
		logN = *p.LogN
		params.LogN = logN
	}

	logSlots := logN - 1
	if p.LogSlots != nil {
		logSlots = *p.LogSlots
	}
	params.LogSlots = logSlots

	// LogP: Default is 61 * max(1, floor(sqrt(#Qi)))
	// For simplicity, we use a common default of [61, 61, 61, 61, 61]
	// If LogP is provided, use it; otherwise compute a reasonable default
	if len(p.LogP) > 0 {
		params.LogP = p.LogP
	} else {
		// Default: 5 primes of size 61
		params.LogP = []int{61, 61, 61, 61, 61}
	}

	// Xs: Default is ring.Ternary{H: 192}
	if p.Xs != nil {
		params.Xs = p.Xs
	} else {
		params.Xs = &ring.Ternary{H: 192}
	}

	// Xe: Default is rlwe.DefaultXe
	if p.Xe != nil {
		params.Xe = p.Xe
	} else {
		params.Xe = &rlwe.DefaultXe
	}

	// CoeffsToSlotsFactorizationDepthAndLogScales (C2S)
	// Default: min(4, max(LogSlots, 1)) levels, each with scale 56
	if len(p.CoeffsToSlotsFactorizationDepthAndLogScales) > 0 {
		params.C2S = p.CoeffsToSlotsFactorizationDepthAndLogScales
	} else {
		depth := int(math.Min(4, math.Max(float64(logSlots), 1)))
		c2s := make([][]int, depth)
		for i := range c2s {
			c2s[i] = []int{56}
		}
		params.C2S = c2s
	}

	// SlotsToCoeffsFactorizationDepthAndLogScales (S2C)
	// Default: min(3, max(LogSlots, 1)) levels, each with scale 39
	if len(p.SlotsToCoeffsFactorizationDepthAndLogScales) > 0 {
		params.S2C = p.SlotsToCoeffsFactorizationDepthAndLogScales
	} else {
		depth := int(math.Min(3, math.Max(float64(logSlots), 1)))
		s2c := make([][]int, depth)
		for i := range s2c {
			s2c[i] = []int{39}
		}
		params.S2C = s2c
	}

	// EvalModLogScale (Mod1LogScale): Default is 60
	if p.EvalModLogScale != nil {
		params.Mod1LogScale = *p.EvalModLogScale
	} else {
		params.Mod1LogScale = 60
	}

	// EphemeralSecretWeight: Default is 32
	if p.EphemeralSecretWeight != nil {
		params.EphemeralSecretWeight = *p.EphemeralSecretWeight
	} else {
		params.EphemeralSecretWeight = 32
	}

	// IterationsParameters: Default is empty Iterations{}
	if p.IterationsParameters != nil {
		params.Iterations = *p.IterationsParameters
	} else {
		params.Iterations = Iterations{}
	}

	// Mod1Type: Default is hefloat.CosDiscrete
	// Since it's not a pointer, we check if it's the zero value
	if p.Mod1Type != 0 {
		params.Mod1Type = p.Mod1Type
	} else {
		params.Mod1Type = hefloat.CosDiscrete
	}

	// LogMessageRatio: Default is 8
	if p.LogMessageRatio != nil {
		params.LogMessageRatio = *p.LogMessageRatio
	} else {
		params.LogMessageRatio = 8
	}

	// K (Mod1Interval): Default is 16
	if p.K != nil {
		params.Mod1Interval = *p.K
	} else {
		params.Mod1Interval = 16
	}

	// Mod1Degree: Default is 30
	if p.Mod1Degree != nil {
		params.Mod1Degree = *p.Mod1Degree
	} else {
		params.Mod1Degree = 30
	}

	// DoubleAngle: Default is 3
	if p.DoubleAngle != nil {
		params.DoubleAngle = *p.DoubleAngle
	} else {
		params.DoubleAngle = 3
	}

	// Mod1InvDegree: Default is 0
	if p.Mod1InvDegree != nil {
		params.Mod1InvDegree = *p.Mod1InvDegree
	} else {
		params.Mod1InvDegree = 0
	}

	// CompactAKS: Default is false
	params.CompactAKS = p.CompactAKS

	// AggregatedFlags: If non-empty, set AggregatedSecondLevel
	// This is a bit of interpretation - if flags are provided, we assume it means aggregated
	params.AggregatedSecondLevel = len(p.AggregatedFlags) > 0

	// EvalRound is set by NewCommonParametersLiteral(false) to false
	// Initialized must be true
	params.Initialized = true

	return params
}

// NewDefaultParametersLiteral creates a defaultParametersLiteral from minimal information.
// It takes a hefloat.ParametersLiteral for the scheme parameters and an optional
// ParametersLiteralWithDefaultValues for the bootstrapping parameters.
// If bootstrappingParams is nil, it uses all defaults.
//
// Example usage:
//
//	schemeParams := hefloat.ParametersLiteral{
//	    LogN:            16,
//	    LogQ:            []int{60, 40, 40, 40, 40},
//	    LogDefaultScale: 40,
//	}
//	logSlots := 15
//	btpParams := &ParametersLiteralWithDefaultValues{
//	    LogSlots: &logSlots,
//	}
//	defaultParams := NewDefaultParametersLiteral(schemeParams, btpParams)
func NewDefaultParametersLiteral(schemeParams hefloat.ParametersLiteral, bootstrappingParams *ParametersLiteralWithDefaultValues) defaultParametersLiteral {
	var btpParams ParametersLiteralWithDefaultValues
	if bootstrappingParams != nil {
		btpParams = *bootstrappingParams
	}
	// If nil, btpParams will be zero value which uses all defaults

	return defaultParametersLiteral{
		SchemeParams:        schemeParams,
		BootstrappingParams: btpParams,
	}
}

// The parameters provided hereunder are the parameters used in the paper
// Bootstrapping for Approximate Homomorphic Encryption with Negligible
// Failure-Probability by Using Sparse-Secret Encapsulation,
// https://eprint.iacr.org/2022/024

// DefaultParametersSparse is a set of default bootstrapping parameters with H=192 as main secret and H=32 as ephemeral secret.
var DefaultParametersSparse = []defaultParametersLiteral{N16QP1546H192H32, N16QP1547H192H32, N16QP1553H192H32} // N15QP768H192H32

// DefaultParametersDense is a set of default bootstrapping parameters with H=N/2 as main secret and H=32 as ephemeral secret.
var DefaultParametersDense = []defaultParametersLiteral{N16QP1767H32768H32, N16QP1788H32768H32, N16QP1793H32768H32} // N15QP880H16384H32

var DefaultParametersSparseLCR = []defaultParametersLiteral{N16QP1546H192H32LCR, N16QP1547H192H32LCR, N16QP1553H192H32LCR}
var DefaultParametersDenseLCR = []defaultParametersLiteral{N16QP1767H32768H32LCR, N16QP1788H32768H32LCR, N16QP1793H32768H32LCR}

var (
	// N16QP1546H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40} (420 bits).
	// SlotsToCoeffs Q: []int{39, 39, 39}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{56, 56, 56, 56}.
	// Precision : 26.6 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1546H192H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 40,
		},
		ParametersLiteralWithDefaultValues{}, // All defaults
	}

	// N16QP1547H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 45, 45, 45, 45, 45} (285 bits).
	// SlotsToCoeffs Q: []int{42, 42, 42}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{58, 58, 58, 58}.
	// Precision : 32.1 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1547H192H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 45, 45, 45, 45, 45},
			LogP:            []int{61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 45,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{42}, {42}, {42}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{58}, {58}, {58}, {58}},
			LogMessageRatio: intPtr(2),
			Mod1InvDegree:   intPtr(7),
		},
	}

	// N16QP1553H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{55, 60, 60, 60, 60, 60, 60, 60, 30} (505 bits).
	// SlotsToCoeffs Q: []int{30, {30, 30}}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{53, 53, 53, 53}.
	// Precision : 19.1 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1553H192H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{55, 60, 60, 60, 60, 60, 60, 60},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 30,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30}, {30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{53}, {53}, {53}, {53}},
			EvalModLogScale: intPtr(55),
		},
	}

	// N15QP768H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{32, 50, 25} (110 bits).
	// SlotsToCoeffs Q: []int{60}.
	// EvalMod Q: []int{50, 50, 50, 50, 50, 50, 50, 50}.
	// CoeffsToSlots Q: []int{49, 49}.
	// Precision : 15.4 bits for 2^{14} slots.
	// Failure : 2^{-139.7} for 2^{14} slots.
	N15QP768H192H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            15,
			LogQ:            []int{33, 50, 25},
			LogP:            []int{51, 51},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 25,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{49}, {49}},
			EvalModLogScale: intPtr(50),
		},
	}

	// N16QP1767H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40} (580 bits).
	// SlotsToCoeffs Q: []int{39, 39, 39}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{56, 56, 56, 56}.
	// Precision : 23.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1767H32768H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40},
			LogP:            []int{61, 61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 40,
		},
		ParametersLiteralWithDefaultValues{LogP: []int{61, 61, 61, 61, 61, 61}}, // All defaults
	}

	// N16QP1788H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 45, 45, 45, 45, 45, 45, 45, 45, 45} (465 bits).
	// SlotsToCoeffs Q: []int{42, 42, 42}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{58, 58, 58, 58}.
	// Precision : 29.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1788H32768H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 45, 45, 45, 45, 45, 45, 45, 45, 45},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 45,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{42}, {42}, {42}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{58}, {58}, {58}, {58}},
			LogMessageRatio: intPtr(2),
			Mod1InvDegree:   intPtr(7),
			LogP:            []int{61, 61, 61, 61, 61},
		},
	}

	// N16QP1793H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{55, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 30} 745 bits.
	// SlotsToCoeffs Q: []int{30, 60}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{53, 53, 53, 53}.
	// Precision : 17.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1793H32768H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{55, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 30},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 30,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30}, {30}, {30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{53}, {53}, {53}, {53}},
			EvalModLogScale: intPtr(55),
			LogP:            []int{61, 61, 61, 61, 61},
		},
	}

	// N15QP880H16384H32 is a default bootstrapping parameters for a main secret with H=16384 and an ephemeral secret with H=32.
	// Residual Q : []int{40, 31, 31, 31, 31} (166 bits).
	// SlotsToCoeffs Q: []int{60}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{52, 52}.
	// Precision : 17.3 bits for 2^{14} slots.
	// Failure : 2^{-139.7} for 2^{14} slots.
	N15QP880H16384H32 = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            15,
			LogQ:            []int{40, 31, 31, 31, 31},
			LogP:            []int{56, 56},
			Xs:              &ring.Ternary{H: 16384},
			LogDefaultScale: 31,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{52}, {52}},
			EvalModLogScale: intPtr(55),
		},
	}

	// N16QP1767H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40} (580 bits).
	// SlotsToCoeffs Q: []int{39, 39, 39}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{56, 56, 56, 56}.
	// Precision : 23.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1767H32768H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40},
			LogP:            []int{61, 61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 40,
		},
		ParametersLiteralWithDefaultValues{}, // All defaults
	}

	// N16QP1788H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 45, 45, 45, 45, 45, 45, 45, 45, 45} (465 bits).
	// SlotsToCoeffs Q: []int{42, 42, 42}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{58, 58, 58, 58}.
	// Precision : 29.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1788H32768H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 45, 45, 45, 45, 45, 45, 45, 45, 45, 45},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 45,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{42}, {42}, {42}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{58}, {58}, {58}, {58}},
			LogMessageRatio: intPtr(2),
			Mod1InvDegree:   intPtr(7),
		},
	}

	// N16QP1793H32768H32 is a default bootstrapping parameters for a main secret with H=32768 and an ephemeral secret with H=32.
	// Residual Q : []int{55, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 30} 745 bits.
	// SlotsToCoeffs Q: []int{30, 60}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{53, 53, 53, 53}.
	// Precision : 17.8 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1793H32768H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{55, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 30},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 32768},
			LogDefaultScale: 30,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30}, {30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{53}, {53}, {53}, {53}},
			EvalModLogScale: intPtr(55),
		},
	}

	// N15QP880H16384H32 is a default bootstrapping parameters for a main secret with H=16384 and an ephemeral secret with H=32.
	// Residual Q : []int{40, 31, 31, 31, 31} (166 bits).
	// SlotsToCoeffs Q: []int{60}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{52, 52}.
	// Precision : 17.3 bits for 2^{14} slots.
	// Failure : 2^{-139.7} for 2^{14} slots.
	N15QP880H16384H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            15,
			LogQ:            []int{40, 31, 31, 31, 31},
			LogP:            []int{56, 56},
			Xs:              &ring.Ternary{H: 16384},
			LogDefaultScale: 31,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{52}, {52}},
			EvalModLogScale: intPtr(55),
		},
	}

	// sparse LCR
	// N16QP1546H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40} (420 bits).
	// SlotsToCoeffs Q: []int{39, 39, 39}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{56, 56, 56, 56}.
	// Precision : 26.6 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1546H192H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 40,
		},
		ParametersLiteralWithDefaultValues{}, // All defaults
	}

	// N16QP1547H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{60, 45, 45, 45, 45} (285 bits).
	// SlotsToCoeffs Q: []int{42, 42, 42}.
	// EvalMod Q: []int{60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60}.
	// CoeffsToSlots Q: []int{58, 58, 58, 58}.
	// Precision : 32.1 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1547H192H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{60, 45, 45, 45, 45, 45, 45},
			LogP:            []int{61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 45,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{42}, {42}, {42}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{58}, {58}, {58}, {58}},
			LogMessageRatio: intPtr(2),
			Mod1InvDegree:   intPtr(7),
		},
	}

	// N16QP1553H192H32 is a default bootstrapping parameters for a main secret with H=192 and an ephemeral secret with H=32.
	// Residual Q : []int{55, 60, 60, 60, 60, 60, 60, 60, 30} (505 bits).
	// SlotsToCoeffs Q: []int{30, {30, 30}}.
	// EvalMod Q: []int{55, 55, 55, 55, 55, 55, 55, 55}.
	// CoeffsToSlots Q: []int{53, 53, 53, 53}.
	// Precision : 19.1 bits for 2^{15} slots.
	// Failure : 2^{-138.7} for 2^{15} slots.
	N16QP1553H192H32LCR = defaultParametersLiteral{
		hefloat.ParametersLiteral{
			LogN:            16,
			LogQ:            []int{55, 60, 60, 60, 60, 60, 60, 60, 60},
			LogP:            []int{61, 61, 61, 61, 61},
			Xs:              &ring.Ternary{H: 192},
			LogDefaultScale: 30,
		},
		ParametersLiteralWithDefaultValues{
			SlotsToCoeffsFactorizationDepthAndLogScales: [][]int{{30}, {30, 30}},
			CoeffsToSlotsFactorizationDepthAndLogScales: [][]int{{53}, {53}, {53}, {53}},
			EvalModLogScale: intPtr(55),
		},
	}
)
