package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"math/rand"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

type SecretConfig struct {
	Dist  ring.DistributionParameters
	Label string
	Kind  string
	P     float64
	H     int
	Sigma float64
	Bound int
}

func parseSecret(spec string) SecretConfig {
	switch {
	case strings.HasPrefix(spec, "p:"):
		p, err := strconv.ParseFloat(spec[2:], 64)
		if err != nil {
			panic(err)
		}
		return SecretConfig{Dist: ring.Ternary{P: p}, Label: fmt.Sprintf("ternary-p%g", p), Kind: "bernoulli", P: p, Bound: 1}
	case strings.HasPrefix(spec, "h:"):
		h, err := strconv.Atoi(spec[2:])
		if err != nil {
			panic(err)
		}
		return SecretConfig{Dist: ring.Ternary{H: h}, Label: fmt.Sprintf("ternary-h%d", h), Kind: "fixed", H: h, Bound: 1}
	default:
		panic(fmt.Errorf("unsupported -secret %q", spec))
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

func radix2FFT(a []complex128, invert bool) {
	n := len(a)
	for i, j := 1, 0; i < n; i++ {
		bit := n >> 1
		for ; j&bit != 0; bit >>= 1 {
			j ^= bit
		}
		j ^= bit
		if i < j {
			a[i], a[j] = a[j], a[i]
		}
	}
	for length := 2; length <= n; length <<= 1 {
		ang := -2.0 * math.Pi / float64(length)
		if invert {
			ang = -ang
		}
		wlen := cmplx.Exp(complex(0, ang))
		for i := 0; i < n; i += length {
			w := complex(1, 0)
			half := length >> 1
			for j := 0; j < half; j++ {
				u := a[i+j]
				v := a[i+j+half] * w
				a[i+j] = u + v
				a[i+j+half] = u - v
				w *= wlen
			}
		}
	}
	if invert {
		invN := complex(1.0/float64(n), 0)
		for i := range a {
			a[i] *= invN
		}
	}
}

func negacyclicDFT(s []float64) []complex128 {
	N := len(s)
	buf := make([]complex128, N)
	for j := 0; j < N; j++ {
		ang := -math.Pi * float64(j) / float64(N)
		buf[j] = complex(s[j], 0) * cmplx.Exp(complex(0, ang))
	}
	radix2FFT(buf, false)
	return buf[:N/2]
}

func negacyclicIDFT(z []complex128) []float64 {
	half := len(z)
	N := 2 * half
	buf := make([]complex128, N)
	for k := 0; k < half; k++ {
		buf[k] = z[k]
		buf[N-1-k] = cmplx.Conj(z[k])
	}
	radix2FFT(buf, true)
	out := make([]float64, N)
	for j := 0; j < N; j++ {
		ang := math.Pi * float64(j) / float64(N)
		out[j] = real(buf[j] * cmplx.Exp(complex(0, ang)))
	}
	return out
}

func buildSlotFreqMap(N int) ([]int, []bool) {
	slots := N / 2
	twoN := 2 * N
	slotFreq := make([]int, slots)
	slotConj := make([]bool, slots)
	pow5 := 1
	for k := 0; k < slots; k++ {
		if pow5 < N {
			slotFreq[k] = (pow5 - 1) / 2
			slotConj[k] = true
		} else {
			slotFreq[k] = (twoN - pow5 - 1) / 2
			slotConj[k] = false
		}
		pow5 = (pow5 * 5) % twoN
	}
	return slotFreq, slotConj
}

type OracleWorker struct {
	params     ckks.Parameters
	encoder    *ckks.Encoder
	eval       *ckks.Evaluator
	encryptor  *rlwe.Encryptor
	decryptor  *rlwe.Decryptor
	slots      int
	mask       []complex128
	offMask    []complex128
	decSlots   []complex128
	ptMask     *rlwe.Plaintext
	ptOff      *rlwe.Plaintext
	decPt      *rlwe.Plaintext
	ctTmp      *rlwe.Ciphertext
	ctTmp2     *rlwe.Ciphertext
	ctOff      *rlwe.Ciphertext
	floodSigma float64
	rng        *rand.Rand
}

func newOracleWorker(params ckks.Parameters, evk rlwe.EvaluationKeySet, pk *rlwe.PublicKey, sk *rlwe.SecretKey, ctLevel int, floodSigma float64) *OracleWorker {
	slots := params.MaxSlots()
	w := &OracleWorker{
		params:     params,
		encoder:    ckks.NewEncoder(params),
		eval:       ckks.NewEvaluator(params, evk),
		encryptor:  rlwe.NewEncryptor(params, pk),
		decryptor:  rlwe.NewDecryptor(params, sk),
		slots:      slots,
		mask:       make([]complex128, slots),
		offMask:    make([]complex128, slots),
		decSlots:   make([]complex128, slots),
		ptMask:     ckks.NewPlaintext(params, ctLevel),
		ptOff:      ckks.NewPlaintext(params, ctLevel),
		decPt:      ckks.NewPlaintext(params, ctLevel),
		ctTmp:      rlwe.NewCiphertext(params, 1, ctLevel),
		ctTmp2:     rlwe.NewCiphertext(params, 1, ctLevel),
		ctOff:      rlwe.NewCiphertext(params, 1, ctLevel),
		floodSigma: floodSigma,
		rng:        rand.New(rand.NewSource(rand.Int63())),
	}
	w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: params.LogMaxSlots()}
	return w
}

func (w *OracleWorker) decryptionOracleRaw(ct *rlwe.Ciphertext) bool {
	w.decPt.MetaData = ct.MetaData
	w.decPt.Resize(0, ct.Level())
	w.decryptor.Decrypt(ct, w.decPt)
	if err := w.encoder.Decode(w.decPt, w.decSlots); err != nil {
		panic(err)
	}
	for _, v := range w.decSlots {
		r, im := real(v), imag(v)
		if w.floodSigma > 0 {
			r += w.rng.NormFloat64() * w.floodSigma
			im += w.rng.NormFloat64() * w.floodSigma
		}
		if r*r+im*im > 1.0 {
			return false
		}
	}
	return true
}

func (w *OracleWorker) decryptionOracleMaj(ct *rlwe.Ciphertext, maj int) bool {
	if maj <= 1 {
		return w.decryptionOracleRaw(ct)
	}
	trues := 0
	for i := 0; i < maj; i++ {
		if w.decryptionOracleRaw(ct) {
			trues++
		}
	}
	return trues*2 > maj
}

func (w *OracleWorker) complexDiskOracle(ct *rlwe.Ciphertext, slotIdx int, alpha, offset complex128, maj int) bool {
	w.mask[slotIdx] = alpha
	w.ptMask.Scale = w.params.DefaultScale()
	w.ptMask.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
	if err := w.encoder.Encode(w.mask, w.ptMask); err != nil {
		w.mask[slotIdx] = 0
		panic(err)
	}
	w.mask[slotIdx] = 0

	if err := w.eval.Mul(ct, w.ptMask, w.ctTmp); err != nil {
		panic(err)
	}
	if offset != 0 {
		w.offMask[slotIdx] = offset
		w.ptOff.Scale = w.ctTmp.Scale
		w.ptOff.MetaData.LogDimensions = ring.Dimensions{Rows: 0, Cols: w.params.LogMaxSlots()}
		if err := w.encoder.Encode(w.offMask, w.ptOff); err != nil {
			w.offMask[slotIdx] = 0
			panic(err)
		}
		w.offMask[slotIdx] = 0
		if err := w.encryptor.Encrypt(w.ptOff, w.ctOff); err != nil {
			panic(err)
		}
		w.ctOff.MetaData = w.ctTmp.MetaData
		if err := w.eval.Sub(w.ctTmp, w.ctOff, w.ctTmp); err != nil {
			panic(err)
		}
	} else {
		w.encryptor.EncryptZero(w.ctOff)
		w.ctOff.MetaData = w.ctTmp.MetaData
		if err := w.eval.Add(w.ctTmp, w.ctOff, w.ctTmp); err != nil {
			panic(err)
		}
	}
	return w.decryptionOracleMaj(w.ctTmp, maj)
}

func runPool(workers, nTasks int, mkWorker func(int) *OracleWorker, fn func(*OracleWorker, int)) {
	if workers <= 1 || nTasks <= 1 {
		w := mkWorker(0)
		for i := 0; i < nTasks; i++ {
			fn(w, i)
		}
		return
	}
	if workers > nTasks {
		workers = nTasks
	}
	var nextIdx atomic.Int64
	var wg sync.WaitGroup
	wg.Add(workers)
	for wid := 0; wid < workers; wid++ {
		go func(id int) {
			defer wg.Done()
			w := mkWorker(id)
			for {
				i := int(nextIdx.Add(1) - 1)
				if i >= nTasks {
					return
				}
				fn(w, i)
			}
		}(wid)
	}
	wg.Wait()
}
