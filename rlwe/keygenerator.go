package rlwe

import (
	"fmt"
	"math/big"

	"github.com/Pro7ech/lattigo/ring"
)

// KeyGenerator is a structure that stores the elements required to create new keys,
// as well as a memory buffer for intermediate values.
type KeyGenerator struct {
	*Encryptor
	Point ring.Point
}

// NewKeyGenerator creates a new KeyGenerator, from which the secret and public keys, as well as EvaluationKeys.
func NewKeyGenerator(params ParameterProvider) *KeyGenerator {
	p := params.GetRLWEParameters()
	return &KeyGenerator{
		Encryptor: NewEncryptor(params, nil),
		Point:     *ring.NewPoint(p.N(), p.MaxLevelQ(), p.MaxLevelP()),
	}
}

// ShallowCopy creates a shallow copy of the receiver in which ll athe read-only data-structures are
// shared with the receiver and the temporary buffers are reallocated. The receiver and the returned
// object can be used concurrently.
func (kgen KeyGenerator) ShallowCopy() *KeyGenerator {
	return &KeyGenerator{
		Encryptor: kgen.Encryptor.ShallowCopy(),
		Point:     *kgen.Point.Clone(),
	}
}

// GenSecretKeyNew generates a new SecretKey.
// Distribution is set according to `rlwe.Parameters.HammingWeight()`.
func (kgen KeyGenerator) GenSecretKeyNew() (sk *SecretKey) {
	sk = NewSecretKey(kgen.params)
	kgen.GenSecretKey(sk)
	return
}

// GenSecretKey generates a SecretKey.
// Distribution is set according to `rlwe.Parameters.HammingWeight()`.
func (kgen KeyGenerator) GenSecretKey(sk *SecretKey) {
	kgen.GenSecretKeyFromSampler(kgen.xuSampler, sk)
}

// GenSecretKeyWithHammingWeightNew generates a new SecretKey with exactly hw non-zero coefficients.
func (kgen *KeyGenerator) GenSecretKeyWithHammingWeightNew(hw int) (sk *SecretKey) {
	sk = NewSecretKey(kgen.params)
	kgen.GenSecretKeyWithHammingWeight(hw, sk)
	return
}

// GenSecretKeyWithHammingWeight generates a SecretKey with exactly hw non-zero coefficients.
func (kgen KeyGenerator) GenSecretKeyWithHammingWeight(hw int, sk *SecretKey) {

	Xs, err := ring.NewSampler(kgen.xuSampler.GetSource(), kgen.params.RingQ().ModuliChain(), &ring.Ternary{H: hw})
	if err != nil {
		// Sanity check, this error should not happen.
		panic(err)
	}

	kgen.GenSecretKeyFromSampler(Xs, sk)
}

func (kgen KeyGenerator) GenSecretKeyFromSampler(sampler ring.Sampler, sk *SecretKey) {

	LevelQ := sk.LevelQ()
	LevelP := sk.LevelP()

	rQ := kgen.params.RingQ().AtLevel(LevelQ)

	var rP ring.RNSRing
	if rP = kgen.params.RingP(); rP.Level() != -1 && LevelP > -1 {
		rP = rP.AtLevel(LevelP)
	}

	sampler.AtLevel(LevelQ).Read(sk.Q)

	if LevelP > -1 {
		ring.ExtendBasisSmallNorm(rQ[0].Modulus, rP.ModuliChain(), sk.Q, sk.P)
	}

	rQ.NTT(sk.Q, sk.Q)
	rQ.MForm(sk.Q, sk.Q)

	if LevelP > -1 {
		rP.NTT(sk.P, sk.P)
		rP.MForm(sk.P, sk.P)
	}
}

// GenPublicKeyNew generates a new public key from the provided SecretKey.
func (kgen KeyGenerator) GenPublicKeyNew(sk *SecretKey) (pk *PublicKey) {
	pk = NewPublicKey(kgen.params)
	kgen.GenPublicKey(sk, pk)
	return
}

// GenPublicKey generates a public key from the provided SecretKey.
func (kgen KeyGenerator) GenPublicKey(sk *SecretKey, pk *PublicKey) {
	if err := kgen.WithKey(sk).EncryptZero(pk.AsCiphertext()); err != nil {
		// Sanity check, this error should not happen.
		panic(err)
	}
}

// GenKeyPairNew generates a new SecretKey and a corresponding public key.
// Distribution is of the SecretKey set according to `rlwe.Parameters.HammingWeight()`.
func (kgen KeyGenerator) GenKeyPairNew() (sk *SecretKey, pk *PublicKey) {
	sk = kgen.GenSecretKeyNew()
	pk = kgen.GenPublicKeyNew(sk)
	return
}

// GenRelinearizationKeyNew generates a new EvaluationKey that will be used to relinearize Ciphertexts during multiplication.
func (kgen KeyGenerator) GenRelinearizationKeyNew(sk *SecretKey, evkParams ...EvaluationKeyParameters) (rlk *RelinearizationKey) {
	levelQ, levelP, dd := ResolveEvaluationKeyParameters(kgen.params, evkParams)
	rlk = &RelinearizationKey{EvaluationKey: EvaluationKey{GadgetCiphertext: *NewGadgetCiphertext(kgen.params, 1, levelQ, levelP, dd)}}
	kgen.GenRelinearizationKey(sk, rlk)
	return
}

// GenRelinearizationKey generates an EvaluationKey that will be used to relinearize Ciphertexts during multiplication.
func (kgen KeyGenerator) GenRelinearizationKey(sk *SecretKey, rlk *RelinearizationKey) {
	kgen.params.RingQ().AtLevel(rlk.LevelQ()).MulCoeffsMontgomery(sk.Q, sk.Q, kgen.BuffQ[2])
	kgen.genEvaluationKey(kgen.BuffQ[2], sk.Point, &rlk.EvaluationKey)
}

// GenGaloisKeyNew generates a new GaloisKey, enabling the automorphism X^{i} -> X^{i * galEl}.
func (kgen KeyGenerator) GenGaloisKeyNew(galEl uint64, sk *SecretKey, evkParams ...EvaluationKeyParameters) (gk *GaloisKey) {
	levelQ, levelP, dd := ResolveEvaluationKeyParameters(kgen.params, evkParams)
	gk = &GaloisKey{
		EvaluationKey: EvaluationKey{GadgetCiphertext: *NewGadgetCiphertext(kgen.params, 1, levelQ, levelP, dd)},
		NthRoot:       kgen.params.GetRLWEParameters().RingQ().NthRoot(),
	}
	kgen.GenGaloisKey(galEl, sk, gk)
	return
}

// GenGaloisKey generates a GaloisKey, enabling the automorphism X^{i} -> X^{i * galEl}.
func (kgen KeyGenerator) GenGaloisKey(galEl uint64, sk *SecretKey, gk *GaloisKey) {

	skIn := sk.Point
	skOut := kgen.Point

	// We encrypt [-a * pi_{k^-1}(sk) + sk, a]
	// This enables to first apply the gadget product, re-encrypting
	// a ciphetext from sk to pi_{k^-1}(sk) and then we apply pi_{k}
	// on the ciphertext.
	galElInv := kgen.params.ModInvGaloisElement(galEl)

	rQ := kgen.params.RingQ().AtLevel(gk.LevelQ())
	index, err := ring.AutomorphismNTTIndex(rQ.N(), rQ.NthRoot(), galElInv)

	// Sanity check, this error should not happen unless the
	// evaluator's buffer thave been improperly tempered with.
	if err != nil {
		panic(err)
	}

	rQ.AutomorphismNTTWithIndex(skIn.Q, index, skOut.Q)

	LevelP := gk.LevelP()
	if rP := kgen.params.RingP(); rP != nil {
		rP = rP.AtLevel(LevelP)
		rP.AutomorphismNTTWithIndex(skIn.P, index, skOut.P)
	}

	kgen.genEvaluationKey(skIn.Q, skOut, &gk.EvaluationKey)

	gk.GaloisElement = galEl
	gk.NthRoot = rQ.NthRoot()
}

// GenGaloisKeys generates the GaloisKey objects for all galois elements in galEls, and stores
// the resulting key for galois element i in gks[i].
// The galEls and gks parameters must have the same length.
func (kgen KeyGenerator) GenGaloisKeys(galEls []uint64, sk *SecretKey, gks []*GaloisKey) {

	// Sanity check
	if len(galEls) != len(gks) {
		panic(fmt.Errorf("galEls and gks must have the same length"))
	}

	for i, galEl := range galEls {
		if gks[i] == nil {
			gks[i] = kgen.GenGaloisKeyNew(galEl, sk)
		} else {
			kgen.GenGaloisKey(galEl, sk, gks[i])
		}
	}
}

// GenGaloisKeysNew generates the GaloisKey objects for all galois elements in galEls, and
// returns the resulting keys in a newly allocated []*GaloisKey.
func (kgen KeyGenerator) GenGaloisKeysNew(galEls []uint64, sk *SecretKey, evkParams ...EvaluationKeyParameters) (gks []*GaloisKey) {
	gks = make([]*GaloisKey, len(galEls))
	for i, galEl := range galEls {
		gks[i] = NewGaloisKey(kgen.params, evkParams...)
		kgen.GenGaloisKey(galEl, sk, gks[i])
	}
	return
}

// GenEvaluationKeysForRingSwapNew generates the necessary EvaluationKeys to switch from a standard ring to to a conjugate invariant ring and vice-versa.
func (kgen KeyGenerator) GenEvaluationKeysForRingSwapNew(skStd, skConjugateInvariant *SecretKey, evkParams ...EvaluationKeyParameters) (stdToci, ciToStd *EvaluationKey) {

	LevelQ := min(skStd.LevelQ(), skConjugateInvariant.LevelQ())

	rQ := kgen.params.RingQ().AtLevel(LevelQ)
	rP := kgen.params.RingP()

	skCIMappedToStandard := &SecretKey{}
	skCIMappedToStandard.Q = rQ.NewRNSPoly()
	if rP.Level() != -1 {
		skCIMappedToStandard.P = rP.NewRNSPoly()
	}

	rQ.UnfoldConjugateInvariantToStandard(skConjugateInvariant.Q, skCIMappedToStandard.Q)

	if rP != nil {
		rQ.INTT(skCIMappedToStandard.Q, kgen.BuffQ[1])
		rQ.IMForm(kgen.BuffQ[1], kgen.BuffQ[1])
		ring.ExtendBasisSmallNorm(rQ[0].Modulus, rP.ModuliChain(), kgen.BuffQ[1], skCIMappedToStandard.P)
		rP.NTT(skCIMappedToStandard.P, skCIMappedToStandard.P)
		rP.MForm(skCIMappedToStandard.P, skCIMappedToStandard.P)
	}

	stdToci = NewEvaluationKey(kgen.params, evkParams...)
	kgen.GenEvaluationKey(skStd, skCIMappedToStandard, stdToci)

	ciToStd = NewEvaluationKey(kgen.params, evkParams...)
	kgen.GenEvaluationKey(skCIMappedToStandard, skStd, ciToStd)

	return
}

// GenEvaluationKeyNew generates a new EvaluationKey, that will re-encrypt a Ciphertext encrypted under the input key into the output key.
// If the ringDegree(skOutput) > ringDegree(skInput),  generates [-a*SkOut + w*P*skIn_{Y^{N/n}} + e, a] in X^{N}.
// If the ringDegree(skOutput) < ringDegree(skInput),  generates [-a*skOut_{Y^{N/n}} + w*P*skIn + e_{N}, a_{N}] in X^{N}.
// Else generates [-a*skOut + w*P*skIn + e, a] in X^{N}.
// The output EvaluationKey is always given in max(N, n) and in the moduli of the output EvaluationKey.
// When re-encrypting a Ciphertext from Y^{N/n} to X^{N}, the Ciphertext must first be mapped to X^{N}
// using SwitchCiphertextRingDegreeNTT(ctSmallDim, nil, ctLargeDim).
// When re-encrypting a Ciphertext from X^{N} to Y^{N/n}, the output of the re-encryption is in still X^{N} and
// must be mapped Y^{N/n} using SwitchCiphertextRingDegreeNTT(ctLargeDim, ringQLargeDim, ctSmallDim).
func (kgen KeyGenerator) GenEvaluationKeyNew(skInput, skOutput *SecretKey, evkParams ...EvaluationKeyParameters) (evk *EvaluationKey) {
	evk = NewEvaluationKey(kgen.params, evkParams...)
	kgen.GenEvaluationKey(skInput, skOutput, evk)
	return
}

// GenEvaluationKey generates an EvaluationKey, that will re-encrypt a Ciphertext encrypted under the input key into the output key.
// If the ringDegree(skOutput) > ringDegree(skInput),  generates [-a*SkOut + w*P*skIn_{Y^{N/n}} + e, a] in X^{N}.
// If the ringDegree(skOutput) < ringDegree(skInput),  generates [-a*skOut_{Y^{N/n}} + w*P*skIn + e_{N}, a_{N}] in X^{N}.
// Else generates [-a*skOut + w*P*skIn + e, a] in X^{N}.
// The output EvaluationKey is always given in max(N, n) and in the moduli of the output EvaluationKey.
// When re-encrypting a Ciphertext from Y^{N/n} to X^{N}, the Ciphertext must first be mapped to X^{N}
// using SwitchCiphertextRingDegreeNTT(ctSmallDim, nil, ctLargeDim).
// When re-encrypting a Ciphertext from X^{N} to Y^{N/n}, the output of the re-encryption is in still X^{N} and
// must be mapped Y^{N/n} using SwitchCiphertextRingDegreeNTT(ctLargeDim, ringQLargeDim, ctSmallDim).
func (kgen KeyGenerator) GenEvaluationKey(skInput, skOutput *SecretKey, evk *EvaluationKey) {

	rQ := kgen.params.RingQ().AtLevel(evk.LevelQ())
	rP := kgen.params.RingP()

	pQ := kgen.BuffQ[0]

	skOut := kgen.Point

	// Maps the smaller key to the largest with Y = X^{N/n}.
	rQ.SwitchRingDegreeNTT(skOutput.Q, kgen.BuffQ[1].At(0), skOut.Q)

	// Extends the modulus P of skOutput to the one of skInput
	if LevelP := evk.LevelP(); LevelP != -1 {
		rQ.INTT(skOut.Q, pQ)
		rQ.IMForm(pQ, pQ)
		ring.ExtendBasisSmallNorm(rQ[0].Modulus, rP.ModuliChain(), pQ, skOut.P)
		rP.NTT(skOut.P, skOut.P)
		rP.MForm(skOut.P, skOut.P)
	}

	// Maps the smaller key to the largest dimension with Y = X^{N/n}.
	rQ.SwitchRingDegreeNTT(skInput.Q, kgen.BuffQ[1].At(0), pQ)

	rQ.INTT(pQ, kgen.BuffQ[1])
	rQ.IMForm(kgen.BuffQ[1], kgen.BuffQ[1])
	ring.ExtendBasisSmallNorm(rQ[0].Modulus, rQ.ModuliChain(), kgen.BuffQ[1], pQ)
	rQ.NTT(pQ, pQ)
	rQ.MForm(pQ, pQ)

	kgen.genEvaluationKey(pQ, skOut, evk)
}

func (kgen KeyGenerator) genEvaluationKey(skIn ring.RNSPoly, skOut ring.Point, evk *EvaluationKey) {

	enc := kgen.WithKey(&SecretKey{Point: skOut})

	pt := &Plaintext{}
	pt.Point = &ring.Point{}
	pt.MetaData = &MetaData{}
	pt.IsNTT = true
	pt.IsMontgomery = true
	pt.Q = skIn

	if err := enc.Encrypt(pt, &evk.GadgetCiphertext); err != nil {
		// Sanity check, this error should not happen.
		panic(err)
	}
}

func (kgen KeyGenerator) genAggregatedEvaluationKey(skIn ring.Point, skOut ring.Point, evk *EvaluationKey) {

	enc := kgen.WithKey(&SecretKey{Point: skOut})

	pt := &Plaintext{}
	pt.Point = &ring.Point{}
	pt.MetaData = &MetaData{}
	pt.IsNTT = true
	pt.IsMontgomery = true
	pt.Q = skIn.Q
	pt.P = skIn.P

	ct := &evk.GadgetCiphertext
	var err error
	if pt.Level() < ct.LevelQ() {
		err = fmt.Errorf("invalid [%T]: [%T].Level() < [%T].LevelQ()", pt, pt, ct)
		panic(err)
	}

	if err = enc.EncryptZero(ct); err != nil {
		return
	}

	rQ := enc.params.RingQ().AtLevel(min(pt.Level(), ct.LevelQ()))
	rP := enc.params.RingP().AtLevel(min(pt.Level(), ct.LevelP()))

	var ptTmpQ, ptTmpP ring.RNSPoly

	if !pt.IsNTT {

		ptTmpQ = enc.BuffQ[1]
		ptTmpP = enc.BuffP[1]

		rQ.NTT(pt.Q, ptTmpQ)
		rP.NTT(pt.P, ptTmpP)

		if !pt.IsMontgomery {
			rQ.MForm(ptTmpQ, ptTmpQ)
			rP.MForm(ptTmpP, ptTmpP)
		}

	} else {

		if !pt.IsMontgomery {
			ptTmpQ = enc.BuffQ[1]
			rQ.MForm(pt.Q, ptTmpQ)
			rP.MForm(pt.P, ptTmpP)
		} else {
			ptTmpQ = pt.Q
			ptTmpP = pt.P
		}
	}

	// for i := range ct.Vector[1].Q {
	// 	for j := range ct.Vector[1].Q[i] {
	// 		ct.Vector[1].Q[i][j].Zero()
	// 		ct.Vector[1].P[i][j].Zero()
	// 		ct.Vector[0].Q[i][j].Zero()
	// 		ct.Vector[0].P[i][j].Zero()
	// 	}
	// }

	if err := AddAggregatedPlaintextToMatrix(rQ, enc.params.RingP(), ptTmpQ, ptTmpP, enc.BuffQ[0], enc.BuffP[0], ct.Vector[0], ct.DigitDecomposition); err != nil {
		// Sanity check, this error should not happen.
		panic(err)
	}

}

// VectorQP is a type alias for a slice of ring.Point, representing a vector of QP polynomials.
// This is used for CompactAKS aggregated key-switching keys.
type VectorQP []ring.Point

func (v VectorQP) BinarySize() (size int) {
	for _, pt := range v {
		size += pt.BinarySize()
	}
	return
}

// GenAggregatedCompactAKSKeyNew generates an aggregated CompactAKS key for key-switching.
// Given `skIn`, `skOut`, and `matrix` for matrix diagonal (as encoded plaintext), calculate
// `(-a * rot-inv(skDense) + rot-inv(m) * skSparse + e, a)`, where `skOut = rot-inv(skDense)` and `skIn = skSparse`.
// This enables CompactAKS rescaling during aggregated key-switching.
func (kgen KeyGenerator) GenAggregatedCompactAKSKeyNew(skIn, skOut *SecretKey, matrix *Plaintext, isOuter bool, fullP bool, levelConserved bool) (evk VectorQP) {
	ringQ := kgen.params.RingQ()
	levelP := skIn.LevelP()
	if !fullP {
		levelP -= 1
	}
	ringP := kgen.params.RingP().AtLevel(levelP)

	levelQ := skIn.LevelQ()

	ct1 := ring.NewPoint(kgen.params.N(), levelQ, levelP)
	ct0 := ring.NewPoint(kgen.params.N(), levelQ, levelP)
	ct1.Q.Zero()
	ct1.P.Zero()
	ct0.Q.Zero()
	ct0.P.Zero()
	evk = VectorQP{*ct0, *ct1}

	var pBigInt *big.Int

	P := ringP.ModuliChain()
	pBigInt = new(big.Int).SetUint64(1)
	pPrimes := P[:1]
	if fullP {
		pPrimes = P
	}
	for _, p_i := range pPrimes {
		pBigInt.Mul(pBigInt, new(big.Int).SetUint64(p_i))
	}

	// skIn * M
	buffQP := ring.NewPoint(kgen.params.N(), levelQ, levelP)
	buffQP.Q.CopyLvl(levelQ, &skIn.Q)
	if levelP > -1 {
		buffQP.P.CopyLvl(levelP, &skIn.P)
	}

	rQ := ringQ.AtLevel(levelQ)
	rQ.MulCoeffsMontgomery(skIn.Q, matrix.Q, buffQP.Q)
	// rQ.IMForm(skIn.Q, buffQP.Q)
	rQ.IMForm(buffQP.Q, buffQP.Q)
	rQ.INTT(buffQP.Q, buffQP.Q)

	// prepare `Q` and `P`
	bigMPSQ := make([]big.Int, kgen.params.N())
	ringQ.PolyToBigintCentered(buffQP.Q, 1, bigMPSQ)
	poolQP := ring.NewPoint(kgen.params.N(), levelQ, levelP)

	tmp := big.NewInt(0)
	qBigInt := ringQ.Modulus() // Q = prod_i q_i

	bigqL := new(big.Int).SetUint64(ringQ.ModuliChain()[levelQ])
	halfqL := big.NewInt(0)
	halfqL.Rsh(bigqL, 1)
	halfQL := big.NewInt(0)
	halfQL.Rsh(qBigInt, 1)

	for i := range bigMPSQ {
		if bigMPSQ[i].CmpAbs(halfQL) == 1 {
			panic("coeffs is greater than QL/2: " + bigMPSQ[i].String())
		}

		// test for only P * skIn
		// P * skIn * M
		if !isOuter {
			bigMPSQ[i].Mul(&bigMPSQ[i], pBigInt)
		}

		// P * skIn * M / q_L: for LCR+AKS the rescaling is folded into the key through an
		// exact integer division, so that no rescaling is needed during the evaluation.
		if levelConserved {
			tmp.Mod(&bigMPSQ[i], bigqL)
			if tmp.Cmp(halfqL) > 0 {
				tmp.Sub(tmp, bigqL)
			}
			bigMPSQ[i].Sub(&bigMPSQ[i], tmp)
			bigMPSQ[i].Div(&bigMPSQ[i], bigqL)
		}

		// (P * skIn * M / q_L) % q_i
		for lvl_q := 0; lvl_q <= levelQ; lvl_q++ {
			tmp.Mod(&bigMPSQ[i], new(big.Int).SetUint64(ringQ.ModuliChain()[lvl_q]))
			poolQP.Q.At(lvl_q)[i] = tmp.Uint64()
		}

		// (P * skIn * M / q_L) % p_i
		if levelP > -1 {
			for lvl_p := 0; lvl_p <= levelP; lvl_p++ {
				tmp.Mod(&bigMPSQ[i], new(big.Int).SetUint64(ringP.ModuliChain()[lvl_p]))
				poolQP.P.At(lvl_p)[i] = tmp.Uint64()
			}
		}
	}

	rQ.NTT(poolQP.Q, poolQP.Q)
	rQ.MForm(poolQP.Q, poolQP.Q)
	if levelP > -1 {
		rP := ringP.AtLevel(levelP)
		rP.NTT(poolQP.P, poolQP.P)
		rP.MForm(poolQP.P, poolQP.P)
	}

	enc := kgen.WithKey(skOut)
	if err := enc.EncryptZero(&Ciphertext{
		Vector: &ring.Vector{
			Q: []ring.RNSPoly{evk[0].Q, evk[1].Q},
			P: []ring.RNSPoly{evk[0].P, evk[1].P},
		},
		MetaData: &MetaData{IsNTT: true, IsMontgomery: true},
	}); err != nil {
		panic(err)
	}

	// test for zero encryption
	// evk[0].Q.Zero()
	// evk[0].P.Zero()
	// evk[1].Q.Zero()
	// evk[1].P.Zero()

	rQ.Add(evk[0].Q, poolQP.Q, evk[0].Q)
	if levelP > -1 {
		rP := ringP.AtLevel(levelP)
		rP.Add(evk[0].P, poolQP.P, evk[0].P)
	}
	return
}

// func (kgen KeyGenerator) GenGaloisKeysNew(galEls []uint64, sk *SecretKey, evkParams ...EvaluationKeyParameters) (gks []*GaloisKey) {
// 	gks = make([]*GaloisKey, len(galEls))
// 	for i, galEl := range galEls {
// 		gks[i] = NewGaloisKey(kgen.params, evkParams...)
// 		kgen.GenGaloisKey(galEl, sk, gks[i])
// 	}
// 	return
// }

// GenAggregatedHybridKeys generates an aggregated hybrid keys for key-switching.
// Given `skIn`, `skOut`, and `matrix` for matrix diagonal (as encoded plaintext), calculate
// `(-a * rot-inv(sk) + rot-inv(m) * sk * P/p0 + e, a)`, where `skOut = rot-inv(sk)` and `skIn = sk`.
// This enables key-switching when there are gaps between `Q` and `alpha * P`.
func (kgen KeyGenerator) GenAggregatedGaloisKeys(galEl uint64, sk *SecretKey, matrix *Plaintext, evkParams ...EvaluationKeyParameters) (gk *GaloisKey) {

	gk = NewGaloisKey(kgen.params, evkParams...)

	skIn := sk.Point.Clone()
	skOut := kgen.Point
	skInTimesPt := sk.Point.Clone()

	// We encrypt [-a * pi_{k^-1}(sk) + sk * m * P/p0, a]
	// This enables to first apply the gadget product, re-encrypting
	// a ciphetext from sk to pi_{k^-1}(sk) and then we apply pi_{k}
	// on the ciphertext.
	galElInv := kgen.params.ModInvGaloisElement(galEl)

	rQ := kgen.params.RingQ().AtLevel(gk.LevelQ())
	index, err := ring.AutomorphismNTTIndex(rQ.N(), rQ.NthRoot(), galElInv)

	// Sanity check, this error should not happen unless the
	// evaluator's buffer thave been improperly tempered with.
	if err != nil {
		panic(err)
	}

	// rQ.IMForm(skIn.Q, skIn.Q)
	// rQ.INTT(skIn.Q, skIn.Q)
	// fmt.Println("skIn.Q:", skIn.Q[0][:8])
	// rQ.NTT(skIn.Q, skIn.Q)
	// rQ.MForm(skIn.Q, skIn.Q)
	// rQ.AutomorphismNTTWithIndex(matrix.Q, index, skInTimesPt.Q)
	rQ.MulCoeffsMontgomery(matrix.Q, skIn.Q, skInTimesPt.Q)
	rQ.AutomorphismNTTWithIndex(skIn.Q, index, skOut.Q)

	LevelP := gk.LevelP()
	if rP := kgen.params.RingP(); rP != nil {
		rP = rP.AtLevel(LevelP)
		rP.AutomorphismNTTWithIndex(skIn.P, index, skOut.P)
		rP.MulCoeffsMontgomery(matrix.P, skIn.P, skInTimesPt.P)
	}

	// WARNING: should we add montgomery form here?

	kgen.genAggregatedEvaluationKey(*skInTimesPt, skOut, &gk.EvaluationKey)

	gk.GaloisElement = galEl
	gk.NthRoot = rQ.NthRoot()

	skInTimesPt = nil
	skIn = nil

	return
}
