package main

import (
	"bufio"
	"fmt"
	"math"
	"math/rand"
	"os"
	"strconv"
	"strings"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

type SecretConfig struct {
	Dist       ring.DistributionParameters
	Label      string
	Kind       string  // "bernoulli", "fixed", "gaussian"
	P          float64 // nonzero probability (for bernoulli)
	H          int     // fixed Hamming weight (for fixed)
	Sigma      float64 // std dev (for gaussian)
	Bound      int     // max |s_i|
	IsGaussian bool
}

// parseSecret accepts p:<probability>, h:<weight>, or g[:<sigma>].
func parseSecret(spec string) SecretConfig {
	switch {
	case strings.HasPrefix(spec, "p:"):
		p, err := strconv.ParseFloat(spec[2:], 64)
		if err != nil {
			panic(fmt.Errorf("bad -secret %q: %w", spec, err))
		}
		return SecretConfig{
			Dist:  ring.Ternary{P: p},
			Label: fmt.Sprintf("ternary-p%g", p),
			Kind:  "bernoulli",
			P:     p,
			Bound: 1,
		}
	case strings.HasPrefix(spec, "h:"):
		h, err := strconv.Atoi(spec[2:])
		if err != nil {
			panic(fmt.Errorf("bad -secret %q: %w", spec, err))
		}
		return SecretConfig{
			Dist:  ring.Ternary{H: h},
			Label: fmt.Sprintf("ternary-h%d", h),
			Kind:  "fixed",
			H:     h,
			Bound: 1,
		}
	case spec == "g" || strings.HasPrefix(spec, "g:"):
		sigma := 3.2
		if strings.HasPrefix(spec, "g:") {
			s, err := strconv.ParseFloat(spec[2:], 64)
			if err != nil {
				panic(fmt.Errorf("bad -secret %q: %w", spec, err))
			}
			sigma = s
		}
		bound := int(math.Ceil(6.0 * sigma))
		return SecretConfig{
			Dist:       ring.DiscreteGaussian{Sigma: sigma, Bound: float64(bound)},
			Label:      fmt.Sprintf("gaussian-s%g", sigma),
			Kind:       "gaussian",
			Sigma:      sigma,
			Bound:      bound,
			IsGaussian: true,
		}
	default:
		panic(fmt.Errorf("bad -secret %q: want p:<float>, h:<int>, or g[:<sigma>]", spec))
	}
}

func bitReverse(x, bits int) int {
	out := 0
	for i := 0; i < bits; i++ {
		out = (out << 1) | (x & 1)
		x >>= 1
	}
	return out
}

func levelOf(ct *rlwe.Ciphertext) int {
	if ct == nil {
		return -1
	}
	return ct.Level()
}

// extractSecret returns centered secret coefficients modulo q0.
func extractSecret(sk *rlwe.SecretKey, ringQ *ring.Ring, N int) []int {
	cp := sk.Value.Q.CopyNew()
	ringQ.INTT(*cp, *cp)
	ringQ.IMForm(*cp, *cp)
	q0 := ringQ.SubRings[0].Modulus
	out := make([]int, N)
	for i := 0; i < N; i++ {
		x := cp.Coeffs[0][i]
		switch {
		case x == 0:
			out[i] = 0
		case x == 1:
			out[i] = 1
		case x == q0-1:
			out[i] = -1
		case x < q0/2:
			out[i] = int(x)
		default:
			out[i] = -int(q0 - x)
		}
	}
	return out
}

// buildShiftedCt returns ct1 = (-pk[0], -pk[1] + Delta) which decrypts to Delta*s - e_pk.
func buildShiftedCt(params ckks.Parameters, pk *rlwe.PublicKey, delta uint64) *rlwe.Ciphertext {
	ringQ := params.RingQ()
	N := params.N()
	ct := rlwe.NewCiphertext(params, 1, params.MaxLevel())

	for limb := 0; limb < params.MaxLevel()+1; limb++ {
		q := ringQ.SubRings[limb].Modulus
		copy(ct.Value[1].Coeffs[limb], pk.Value[1].Q.Coeffs[limb])
		for i := 0; i < N; i++ {
			if v := ct.Value[1].Coeffs[limb][i]; v != 0 {
				ct.Value[1].Coeffs[limb][i] = q - v
			}
		}
	}
	deltaPoly := ringQ.NewPoly()
	for limb := 0; limb < params.MaxLevel()+1; limb++ {
		q := ringQ.SubRings[limb].Modulus
		dmod := delta % q
		for i := 0; i < N; i++ {
			deltaPoly.Coeffs[limb][i] = 0
		}
		deltaPoly.Coeffs[limb][0] = dmod
	}
	ringQ.NTT(deltaPoly, deltaPoly)
	ringQ.MForm(deltaPoly, deltaPoly)
	ringQ.Add(ct.Value[1], deltaPoly, ct.Value[1])

	for limb := 0; limb < params.MaxLevel()+1; limb++ {
		q := ringQ.SubRings[limb].Modulus
		copy(ct.Value[0].Coeffs[limb], pk.Value[0].Q.Coeffs[limb])
		for i := 0; i < N; i++ {
			if v := ct.Value[0].Coeffs[limb][i]; v != 0 {
				ct.Value[0].Coeffs[limb][i] = q - v
			}
		}
	}
	ringQ.IMForm(ct.Value[0], ct.Value[0])
	ringQ.IMForm(ct.Value[1], ct.Value[1])
	ct.MetaData.IsNTT = true
	ct.MetaData.IsMontgomery = false
	ct.MetaData.IsBatched = true
	ct.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	ct.MetaData.Scale = rlwe.NewScale(math.Exp2(float64(params.LogDefaultScale())))
	return ct
}

func verifyShiftedCt(params ckks.Parameters, dec *rlwe.Decryptor, ct *rlwe.Ciphertext, secret []int, delta uint64) {
	ringQ := params.RingQ().AtLevel(ct.Level())
	pt := dec.DecryptNew(ct)
	cp := pt.Value.CopyNew()
	if pt.IsNTT {
		ringQ.INTT(*cp, *cp)
	}
	if pt.IsMontgomery {
		ringQ.IMForm(*cp, *cp)
	}
	q0 := ringQ.SubRings[0].Modulus
	match := 0
	maxDev := uint64(0)
	for i := 0; i < params.N(); i++ {
		x := cp.Coeffs[0][i]
		sv := int64(secret[i])
		mag := uint64(sv)
		if sv < 0 {
			mag = uint64(-sv)
		}
		prod := (mag % q0) * (delta % q0) % q0
		var expected uint64
		if sv >= 0 {
			expected = prod
		} else {
			expected = (q0 - prod) % q0
		}
		var diff uint64
		if x >= expected {
			diff = x - expected
		} else {
			diff = expected - x
		}
		if diff > q0/2 {
			diff = q0 - diff
		}
		if diff < (1 << 20) {
			match++
		}
		if diff > maxDev {
			maxDev = diff
		}
	}
	fmt.Printf("Step1 verify: coeffs within 2^20 of Delta*s: %d / %d   max dev = 2^%.2f\n",
		match, params.N(), math.Log2(float64(maxDev)+1.0))
}

func measureC2SNoise(params ckks.Parameters, enc *ckks.Encoder, dec *rlwe.Decryptor, ctReal, ctImag *rlwe.Ciphertext, secret []int) float64 {
	N := params.N()
	slots := params.MaxSlots()
	rr := make([]complex128, slots)
	ii := make([]complex128, slots)
	_ = enc.Decode(dec.DecryptNew(ctReal), rr)
	if ctImag != nil {
		_ = enc.Decode(dec.DecryptNew(ctImag), ii)
	}
	logS := params.LogMaxSlots()
	maxResid := 0.0
	sumSq := 0.0
	count := 0
	for k := 0; k < slots; k++ {
		coeffReal := bitReverse(k, logS)
		ar := math.Abs(real(rr[k]) - float64(secret[coeffReal]))
		if ar > maxResid {
			maxResid = ar
		}
		sumSq += ar * ar
		count++
		if ctImag != nil {
			coeffImag := bitReverse(k, logS) + N/2
			ai := math.Abs(real(ii[k]) - float64(secret[coeffImag]))
			if ai > maxResid {
				maxResid = ai
			}
			sumSq += ai * ai
			count++
		}
	}
	stddev := math.Sqrt(sumSq / float64(count))
	scale := ctReal.Scale.Float64()
	fmt.Printf("EMPIRICAL_BC2S max_slot_residual=%.3e std_slot_residual=%.3e scale=2^%.2f\n",
		maxResid, stddev, math.Log2(scale))
	return maxResid
}

// OracleWorker owns per-goroutine Lattigo evaluators, encoder, encryptor, decryptor,
// and pre-allocated buffers so zero FFT tables or large slices are reallocated per query.
type OracleWorker struct {
	params    ckks.Parameters
	encoder   *ckks.Encoder
	eval      *ckks.Evaluator
	encryptor *rlwe.Encryptor
	decryptor *rlwe.Decryptor

	slots    int
	mask     []complex128
	mask2    []complex128
	offMask  []complex128
	decSlots []complex128
	ptMask   *rlwe.Plaintext
	ptMask2  *rlwe.Plaintext
	ptOff    *rlwe.Plaintext
	decPt    *rlwe.Plaintext
	ctTmp    *rlwe.Ciphertext
	ctTmp2   *rlwe.Ciphertext
	ctOff    *rlwe.Ciphertext
	level    int

	oracleFlip float64
	majority   int
	floodSigma float64
	rng        *rand.Rand
}

var (
	globalOracleFlip float64
	globalMajority   = 1
	globalFloodSigma float64
)

func newOracleWorker(params ckks.Parameters, evk rlwe.EvaluationKeySet, pk *rlwe.PublicKey, sk *rlwe.SecretKey, ctLevel int) *OracleWorker {
	slots := params.MaxSlots()
	w := &OracleWorker{
		params:     params,
		encoder:    ckks.NewEncoder(params),
		eval:       ckks.NewEvaluator(params, evk),
		encryptor:  rlwe.NewEncryptor(params, pk),
		decryptor:  rlwe.NewDecryptor(params, sk),
		slots:      slots,
		mask:       make([]complex128, slots),
		mask2:      make([]complex128, slots),
		offMask:    make([]complex128, slots),
		decSlots:   make([]complex128, slots),
		ptMask:     ckks.NewPlaintext(params, ctLevel),
		ptMask2:    ckks.NewPlaintext(params, ctLevel),
		ptOff:      ckks.NewPlaintext(params, ctLevel),
		decPt:      ckks.NewPlaintext(params, ctLevel),
		ctTmp:      rlwe.NewCiphertext(params, 1, ctLevel),
		ctTmp2:     rlwe.NewCiphertext(params, 1, ctLevel),
		ctOff:      rlwe.NewCiphertext(params, 1, ctLevel),
		level:      ctLevel,
		oracleFlip: globalOracleFlip,
		majority:   globalMajority,
		floodSigma: globalFloodSigma,
		rng:        rand.New(rand.NewSource(int64(ctLevel)*1000003 + rand.Int63())),
	}
	if w.majority < 1 {
		w.majority = 1
	}
	w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	w.ptMask2.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	return w
}

// decryptionOracle evaluates the exact same 1-bit reaction oracle: max_k |Dec(ct)[k]| <= 1.0,
// optionally perturbed by noise-flooding (floodSigma) and/or binary symmetric channel flip (oracleFlip).
func (w *OracleWorker) decryptionOracleRaw(ct *rlwe.Ciphertext) (bool, error) {
	w.decPt.MetaData = ct.MetaData
	w.decPt.Resize(0, ct.Level())
	w.decryptor.Decrypt(ct, w.decPt)
	if err := w.encoder.Decode(w.decPt, w.decSlots); err != nil {
		return false, err
	}
	res := true
	for _, v := range w.decSlots {
		r, im := real(v), imag(v)
		if w.floodSigma > 0 {
			r += w.rng.NormFloat64() * w.floodSigma
			im += w.rng.NormFloat64() * w.floodSigma
		}
		if r*r+im*im > 1.0 {
			res = false
			break
		}
	}
	if w.oracleFlip > 0 && w.rng.Float64() < w.oracleFlip {
		res = !res
	}
	return res, nil
}

func (w *OracleWorker) decryptionOracle(ct *rlwe.Ciphertext) (bool, error) {
	if w.majority <= 1 {
		return w.decryptionOracleRaw(ct)
	}
	trues := 0
	for r := 0; r < w.majority; r++ {
		ok, err := w.decryptionOracleRaw(ct)
		if err != nil {
			return false, err
		}
		if ok {
			trues++
		}
	}
	return trues*2 > w.majority, nil
}

// complexDiskOracle tests |alpha * z[slotIdx] - offset| <= 1.0 with fresh RLWE rerandomization.
// Notice: a single Encrypt(ptOff) or EncryptZero already adds a fresh RLWE encryption of 0,
// eliminating the redundant double encryption in the baseline signOracle.
func (w *OracleWorker) complexDiskOracle(ct *rlwe.Ciphertext, slotIdx int, alpha, offset complex128) (bool, error) {
	w.mask[slotIdx] = alpha
	w.ptMask.Scale = w.params.DefaultScale()
	w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
	if err := w.encoder.Encode(w.mask, w.ptMask); err != nil {
		w.mask[slotIdx] = 0
		return false, err
	}
	w.mask[slotIdx] = 0

	if err := w.eval.Mul(ct, w.ptMask, w.ctTmp); err != nil {
		return false, err
	}

	if offset != 0 {
		w.offMask[slotIdx] = offset
		w.ptOff.Scale = w.ctTmp.Scale
		w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
		if err := w.encoder.Encode(w.offMask, w.ptOff); err != nil {
			w.offMask[slotIdx] = 0
			return false, err
		}
		w.offMask[slotIdx] = 0
		if err := w.encryptor.Encrypt(w.ptOff, w.ctOff); err != nil {
			return false, err
		}
		w.ctOff.MetaData = w.ctTmp.MetaData
		if err := w.eval.Sub(w.ctTmp, w.ctOff, w.ctTmp); err != nil {
			return false, err
		}
	} else {
		w.encryptor.EncryptZero(w.ctOff)
		w.ctOff.MetaData = w.ctTmp.MetaData
		if err := w.eval.Add(w.ctTmp, w.ctOff, w.ctTmp); err != nil {
			return false, err
		}
	}
	return w.decryptionOracle(w.ctTmp)
}

// intervalOracle tests |alpha * (z[slotIdx] - center)| <= 1.0 for real slots.
// Optimization: shifts ct by Enc(center * e_k) at scale Delta (avoiding Delta^2 big.Float
// encoding of the offset at logD >= 50), multiplies by alpha * e_k, and safely rescales to
// level 0 (1 limb) whenever maxScaledMag < 0.35 * (q0 / Delta).
func (w *OracleWorker) intervalOracle(ct *rlwe.Ciphertext, slotIdx int, alpha, center float64) (bool, error) {
	return w.intervalOracleBounded(ct, slotIdx, alpha, center, 0)
}

func (w *OracleWorker) intervalOracleBounded(ct *rlwe.Ciphertext, slotIdx int, alpha, center, maxScaledMag float64) (bool, error) {
	// Step 1: ctTmp2 = ct - Enc(center * e_slotIdx) (or ct + Enc(0)) at level 1, scale Delta.
	if center != 0 {
		w.offMask[slotIdx] = complex(center, 0)
		w.ptOff.Resize(0, ct.Level())
		w.ptOff.Scale = ct.Scale
		w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
		err := w.encoder.Encode(w.offMask, w.ptOff)
		w.offMask[slotIdx] = 0
		if err != nil {
			return false, err
		}
		w.ctOff.Resize(1, ct.Level())
		if err := w.encryptor.Encrypt(w.ptOff, w.ctOff); err != nil {
			return false, err
		}
		w.ctOff.MetaData = ct.MetaData
		w.ctTmp2.Resize(1, ct.Level())
		if err := w.eval.Sub(ct, w.ctOff, w.ctTmp2); err != nil {
			return false, err
		}
	} else {
		w.ctOff.Resize(1, ct.Level())
		w.encryptor.EncryptZero(w.ctOff)
		w.ctOff.MetaData = ct.MetaData
		w.ctTmp2.Resize(1, ct.Level())
		if err := w.eval.Add(ct, w.ctOff, w.ctTmp2); err != nil {
			return false, err
		}
	}

	// Step 2: ctTmp = ctTmp2 * Encode(alpha * e_slotIdx) at level 1, scale Delta^2.
	w.mask[slotIdx] = complex(alpha, 0)
	w.ptMask.Resize(0, ct.Level())
	w.ptMask.Scale = w.params.DefaultScale()
	w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
	err := w.encoder.Encode(w.mask, w.ptMask)
	w.mask[slotIdx] = 0
	if err != nil {
		return false, err
	}
	w.ctTmp.Resize(1, ct.Level())
	if err := w.eval.Mul(w.ctTmp2, w.ptMask, w.ctTmp); err != nil {
		return false, err
	}

	// Step 3: Safely rescale to level 0 (1 limb, native float64 decode) ONLY when:
	//   (a) post-rescale scale Delta^2 / q_1 keeps >= 25 bits of precision, AND
	//   (b) maxScaledMag < 0.35 * (q_0 / newScale) so no wraparound mod q_0 is possible.
	if w.ctTmp.Level() >= 1 && maxScaledMag > 0 {
		ringQ := w.params.RingQ()
		q0 := float64(ringQ.SubRings[0].Modulus)
		qTop := float64(ringQ.SubRings[w.ctTmp.Level()].Modulus)
		newScale := w.ctTmp.Scale.Float64() / qTop
		if newScale >= math.Exp2(25.0) {
			headroom := q0 / newScale
			if maxScaledMag < 0.35*headroom {
				if err := w.eval.Rescale(w.ctTmp, w.ctTmp); err != nil {
					return false, err
				}
			}
		}
	}
	return w.decryptionOracle(w.ctTmp)
}

// unifiedSubsetOracle tests whether ANY slot in slotsR (of ctReal) OR slotsI (of ctImag) is nonzero.
// Both ciphertexts are combined into a SINGLE query via ctReal*mR + ctImag*(i*mI) with zero rotations.
func (w *OracleWorker) unifiedSubsetOracle(ctReal, ctImag *rlwe.Ciphertext, slotsR, slotsI []int, alpha float64) (bool, error) {
	hasR := len(slotsR) > 0
	hasI := len(slotsI) > 0
	if !hasR && !hasI {
		return false, nil
	}

	if hasR {
		for _, k := range slotsR {
			w.mask[k] = complex(alpha, 0)
		}
		w.ptMask.Scale = w.params.DefaultScale()
		w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
		err := w.encoder.Encode(w.mask, w.ptMask)
		for _, k := range slotsR {
			w.mask[k] = 0
		}
		if err != nil {
			return false, err
		}
		if err := w.eval.Mul(ctReal, w.ptMask, w.ctTmp); err != nil {
			return false, err
		}
	}

	if hasI {
		for _, k := range slotsI {
			w.mask2[k] = complex(0, alpha) // multiply by i * alpha into imaginary axis
		}
		w.ptMask2.Scale = w.params.DefaultScale()
		w.ptMask2.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
		err := w.encoder.Encode(w.mask2, w.ptMask2)
		for _, k := range slotsI {
			w.mask2[k] = 0
		}
		if err != nil {
			return false, err
		}
		if hasR {
			if err := w.eval.Mul(ctImag, w.ptMask2, w.ctTmp2); err != nil {
				return false, err
			}
			if err := w.eval.Add(w.ctTmp, w.ctTmp2, w.ctTmp); err != nil {
				return false, err
			}
		} else {
			if err := w.eval.Mul(ctImag, w.ptMask2, w.ctTmp); err != nil {
				return false, err
			}
		}
	}

	w.encryptor.EncryptZero(w.ctOff)
	w.ctOff.MetaData = w.ctTmp.MetaData
	if err := w.eval.Add(w.ctTmp, w.ctOff, w.ctTmp); err != nil {
		return false, err
	}
	valid, err := w.decryptionOracle(w.ctTmp)
	if err != nil {
		return false, err
	}
	return !valid, nil // true = defective present in subset
}

// exportMultiLimbLWE writes the reduced RLWE instance over ALL RNS limbs of pk:
//   b_rem + A_U * s_U = e (mod q_l) for each limb l,
// where b_rem = b + A_{known} * s_{known} (mod q_l).
// modeLabel is "sign" (s_U in {-1,+1}) or "ternary" (s_U in {-1,0,+1}).
func exportMultiLimbLWE(params ckks.Parameters, pk *rlwe.PublicKey, unknownIdx []int, knownSecret []int, trueSecret []int, modeLabel, path string) error {
	ringQ := params.RingQ()
	N := params.N()
	numLimbs := params.MaxLevel() + 1

	aCp := pk.Value[1].Q.CopyNew()
	ringQ.INTT(*aCp, *aCp)
	ringQ.IMForm(*aCp, *aCp)
	bCp := pk.Value[0].Q.CopyNew()
	ringQ.INTT(*bCp, *bCp)
	ringQ.IMForm(*bCp, *bCp)

	isUnknown := make([]bool, N)
	for _, idx := range unknownIdx {
		isUnknown[idx] = true
	}

	// Build known polynomial s_known in NTT form so we can compute b_rem = b + a*s_known in O(N log N).
	sKnownPoly := ringQ.NewPoly()
	for limb := 0; limb < numLimbs; limb++ {
		q := ringQ.SubRings[limb].Modulus
		for i := 0; i < N; i++ {
			if isUnknown[i] {
				sKnownPoly.Coeffs[limb][i] = 0
				continue
			}
			v := knownSecret[i]
			if v >= 0 {
				sKnownPoly.Coeffs[limb][i] = uint64(v) % q
			} else {
				sKnownPoly.Coeffs[limb][i] = (q - (uint64(-v) % q)) % q
			}
		}
	}
	ringQ.NTT(sKnownPoly, sKnownPoly)
	ringQ.MForm(sKnownPoly, sKnownPoly)

	// a * s_known in NTT+MForm (pk.Value[1].Q is already NTT+MForm!).
	prod := ringQ.NewPoly()
	ringQ.MulCoeffsMontgomery(pk.Value[1].Q, sKnownPoly, prod)
	// b_rem = pk.Value[0].Q + prod (both NTT+MForm)
	bRem := ringQ.NewPoly()
	ringQ.Add(pk.Value[0].Q, prod, bRem)
	ringQ.INTT(bRem, bRem)
	ringQ.IMForm(bRem, bRem)

	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := bufio.NewWriter(f)
	defer w.Flush()

	fmt.Fprintf(w, "mode %s\n", modeLabel)
	fmt.Fprintf(w, "n %d\n", N)
	fmt.Fprintf(w, "k %d\n", len(unknownIdx))
	fmt.Fprintf(w, "limbs %d\n", numLimbs)
	fmt.Fprint(w, "moduli")
	for l := 0; l < numLimbs; l++ {
		fmt.Fprintf(w, " %d", ringQ.SubRings[l].Modulus)
	}
	fmt.Fprint(w, "\nunknown")
	for _, idx := range unknownIdx {
		fmt.Fprintf(w, " %d", idx)
	}
	fmt.Fprint(w, "\ns_true")
	for _, idx := range unknownIdx {
		fmt.Fprintf(w, " %d", trueSecret[idx])
	}
	fmt.Fprint(w, "\n")
	for l := 0; l < numLimbs; l++ {
		fmt.Fprintf(w, "a_%d", l)
		for i := 0; i < N; i++ {
			fmt.Fprintf(w, " %d", aCp.Coeffs[l][i])
		}
		fmt.Fprintf(w, "\nb_%d", l)
		for i := 0; i < N; i++ {
			fmt.Fprintf(w, " %d", bRem.Coeffs[l][i])
		}
		fmt.Fprint(w, "\n")
	}
	fmt.Printf("LWE_EXPORT mode=%s path=%s n=%d k=%d limbs=%d\n", modeLabel, path, N, len(unknownIdx), numLimbs)
	return nil
}
