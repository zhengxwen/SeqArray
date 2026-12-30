// ===========================================================
//
// Index.cpp: Indexing Objects
//
// Copyright (C) 2016-2026    Xiuwen Zheng
//
// This file is part of SeqArray.
//
// SeqArray is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License Version 3 as
// published by the Free Software Foundation.
//
// SeqArray is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with SeqArray.
// If not, see <http://www.gnu.org/licenses/>.

#include <cstdio>
#include <algorithm>
#include "Index.h"
#include <sys/stat.h>

using namespace std;


#ifdef NO_R_v3_3
extern "C"
{
extern Rconnection getConnection(int n);
COREARRAY_DLL_LOCAL Rconnection My_R_GetConnection(SEXP x)
	{ return getConnection(Rf_asInteger(x)); }
}
#endif


namespace SeqArray
{

COREARRAY_DLL_LOCAL const char *ERR_INDEX_VALUE =
	"'%s' should not contain negative values or NA.";
COREARRAY_DLL_LOCAL const char *ERR_INDEX_SUM =
	"The sum of '%s' should be the length of '%s' (%lld != %d), "
	"the GDS file might be damaged.";


// ===========================================================
// Indexing object
// ===========================================================

CIndex::CIndex()
{
	TotalLength = Position = 0;
	AccSum = 0;
	AccIndex = AccOffset = 0;
	has_index = false;
	val_max = 0; val_sum = 0;
}

/// the first n bits (0 < n <= 64) are ones
static inline C_UInt64 bit_mask(size_t n)
{
	return (n >= 64) ? ~C_UInt64(0) : ((C_UInt64(1) << n) - 1);
}

/// the index of the lowest bit that is one, w != 0
static inline int bit_first(C_UInt64 w)
{
	return POPCNT_U64((w & (~w + 1)) - 1);
}

/// pack n values (n <= 64) to bits, 1 for any non-zero value
static inline C_UInt64 bit_pack(const C_BOOL *p, size_t n)
{
	C_UInt64 w = 0;
	size_t i = 0;
#ifdef COREARRAY_ENDIAN_LITTLE
	for (; i+8 <= n; i+=8)
	{
		C_UInt64 x;
		memcpy(&x, p + i, 8);
		if (x == 0) continue;
		// the lowest bit in each byte is one if the byte is not zero
		x |= x >> 4; x &= 0x0F0F0F0F0F0F0F0FULL;
		x |= x >> 2; x &= 0x0303030303030303ULL;
		x |= x >> 1; x &= 0x0101010101010101ULL;
		// gather the lowest bits
		w |= ((x * 0x0102040810204080ULL) >> 56) << i;
	}
#endif
	for (; i < n; i++) w |= C_UInt64(p[i] != 0) << i;
	return w;
}

/// append a run
static inline void rle_append(vector<int> &val, vector<C_UInt32> &len, int v,
	C_UInt32 n)
{
	if (!val.empty() && (val.back() == v))
	{
		len.back() += n;
	} else {
		val.push_back(v); len.push_back(n);
	}
}

void CIndex::BitsToRLE(size_t n)
{
	const size_t nw = (n + 63) >> 6;
	for (size_t i=0; i < n; )
	{
		// find the next variant with a different value
		const int v = BitValue(i);
		const C_UInt64 flip = v ? ~C_UInt64(0) : 0;
		size_t k = i >> 6;
		C_UInt64 w = (Bits[k] ^ flip) & (~C_UInt64(0) << (i & 63));
		while ((w == 0) && (++k < nw)) w = Bits[k] ^ flip;
		size_t j = (w != 0) ? ((k << 6) + bit_first(w)) : n;
		if (j > n) j = n;
		rle_append(Values, Lengths, v, j - i);
		i = j;
	}
}

C_Int64 CIndex::BitRank(size_t pos) const
{
	const size_t k = pos >> 6;
	C_Int64 s = BitSum[k >> 3];
	for (size_t i=k & ~size_t(7); i < k; i++) s += POPCNT_U64(Bits[i]);
	if (pos & 63) s += POPCNT_U64(Bits[k] & bit_mask(pos & 63));
	return s;
}

/// the number of variants read each time in CIndex, a multiple of 64
static const ssize_t INDEX_BUF_SIZE = 65536;

/// the parameters of read_bits_thread()
struct TReadBits
{
	C_UInt64 *bits;  ///< the output
	size_t n;        ///< the number of variants
	int nthread;     ///< the number of threads
};

/// called by the i-th thread to read its own part of a dBit1 node
static void read_bits_thread(PdAbstractArray node, int i, void *param)
{
	const TReadBits &pm = *(const TReadBits*)param;
	C_BOOL buf[INDEX_BUF_SIZE];
	// the variants are divided evenly, no two threads write the same element
	//     of 'bits', since INDEX_BUF_SIZE is a multiple of 64
	const C_Int64 nb = (pm.n + INDEX_BUF_SIZE - 1) / INDEX_BUF_SIZE;
	for (C_Int64 k=nb*i/pm.nthread, ke=nb*(i+1)/pm.nthread; k < ke; k++)
	{
		const C_Int64 st = k * INDEX_BUF_SIZE, m = pm.n - st;
		C_Int32 start = st, n = (m < INDEX_BUF_SIZE) ? m : INDEX_BUF_SIZE;
		GDS_Array_ReadData(node, &start, &n, buf, svInt8);
		C_UInt64 *pw = pm.bits + (st >> 6);
		for (C_Int32 j=0; j < n; j+=64)
			*pw++ = bit_pack(buf + j, (n - j < 64) ? (n - j) : 64);
	}
}

bool CIndex::ReadBits(PdContainer Obj, int num_thread)
{
	// no R function is called here, so the additional files are always closed
	CThreadNodes nodes(Obj, num_thread);
	if (nodes.NumThread() <= 1) return false;
	TReadBits pm;
	pm.bits = &Bits[0]; pm.n = TotalLength; pm.nthread = nodes.NumThread();
	nodes.Run(read_bits_thread, &pm);
	return true;
}

void CIndex::Init(PdContainer Obj, const char *varname, int num_thread)
{
	const ssize_t SIZE = INDEX_BUF_SIZE;
	// not on the stack, since an exception (e.g., a damaged index) crashes R on
	//     Linux ARM64 if a function has more than 256KB on the stack (GCC bug)
	vector<int> BufInt(SIZE);
	vector<C_BOOL> BufBool(SIZE);
	int *const Buffer = &BufInt[0];
	C_BOOL *const BufBit = &BufBool[0];
	Values.clear();
	Lengths.clear();
	Bits.clear();
	BitSum.clear();
	C_Int64 n = GDS_Array_GetTotalCount(Obj);
	if (n > INT_MAX)
		throw ErrSeqArray("Invalid dimension in CIndex.");
	char classname[32] = { 0 };
	GDS_Node_GetClassName(Obj, classname, sizeof(classname));
	const bool is_bit1 = (strcmp(classname, "dBit1") == 0);

	CdIterator it;
	GDS_Iter_GetStart(Obj, &it);
	TotalLength = n;
	// use Bits until there is a value > 1
	bool use_bit = true;
	Bits.resize((TotalLength + 63) >> 6);
	if (is_bit1 && (num_thread > 1) && ReadBits(Obj, num_thread))
		n = 0;  // all values are in Bits

	for (size_t start=0; n > 0; )
	{
		const ssize_t m = (n <= SIZE) ? n : SIZE;
		if (is_bit1)
		{
			GDS_Iter_RData(&it, BufBit, m, svInt8);
		} else {
			GDS_Iter_RData(&it, Buffer, m, svInt32);
			int vmin = 0, vmax = 0;
			for (ssize_t i=0; i < m; i++)
			{
				if (Buffer[i] < vmin) vmin = Buffer[i];
				if (Buffer[i] > vmax) vmax = Buffer[i];
			}
			if (vmin < 0)
				throw ErrSeqArray(ERR_INDEX_VALUE, varname ? varname : "index");
			if (use_bit && (vmax > 1))
			{
				use_bit = false;
				BitsToRLE(start);
				vector<C_UInt64>().swap(Bits);
			}
			if (use_bit)
				for (ssize_t i=0; i < m; i++) BufBit[i] = Buffer[i];
		}
		if (use_bit)
		{
			C_UInt64 *pw = &Bits[start >> 6];
			for (ssize_t i=0; i < m; i+=64)
				*pw++ = bit_pack(BufBit + i, (m - i < 64) ? (m - i) : 64);
		} else {
			for (ssize_t i=0; i < m; )
			{
				const int v = Buffer[i];
				ssize_t j = i + 1;
				while ((j < m) && (Buffer[j] == v)) j++;
				rle_append(Values, Lengths, v, j - i);
				i = j;
			}
		}
		start += m; n -= m;
	}

	if (use_bit)
	{
		// the number of runs in Bits
		size_t n_run = 0;
		C_UInt64 last = Bits.empty() ? 0 : (~Bits[0] & 1);
		for (size_t i=0; i < Bits.size(); i++)
		{
			const C_UInt64 w = Bits[i];
			const size_t k = TotalLength - (i << 6);
			// ones if different from the previous value
			n_run += POPCNT_U64((w ^ ((w << 1) | last)) & bit_mask(k));
			last = w >> 63;
		}
		// use the one with less memory
		const size_t n_sum = (Bits.size() + 7) >> 3;
		if (n_run*(sizeof(int) + sizeof(C_UInt32)) <=
			Bits.size()*sizeof(C_UInt64) + n_sum*sizeof(C_UInt32))
		{
			Values.reserve(n_run); Lengths.reserve(n_run);
			BitsToRLE(TotalLength);
			vector<C_UInt64>().swap(Bits);
		} else {
			BitSum.resize(n_sum);
			C_UInt32 sum = 0;
			for (size_t i=0; i < Bits.size(); i++)
			{
				if ((i & 7) == 0) BitSum[i >> 3] = sum;
				sum += POPCNT_U64(Bits[i]);
			}
		}
	}

	Position = 0;
	AccSum = 0;
	AccIndex = AccOffset = 0;
	has_index = true;
	val_max = Bits.empty() ? 0 : 1;
	val_sum = 0;
	for (size_t i=0; i < Bits.size(); i++)
		val_sum += POPCNT_U64(Bits[i]);
	for (size_t i=0; i < Values.size(); i++)
	{
		if (Values[i] > val_max) val_max = Values[i];
		val_sum += C_Int64(Values[i]) * Lengths[i];
	}
}

void CIndex::InitOne(int num)
{
	Values.clear();
	Values.push_back(1);
	Lengths.clear();
	Lengths.push_back(num);
	Bits.clear();
	BitSum.clear();
	TotalLength = num;
	Position = 0;
	AccSum = 0;
	AccIndex = AccOffset = 0;
	has_index = false;
	val_max = 1; val_sum = num;
}

void CIndex::GetInfo(size_t pos, C_Int64 &Sum, int &Value)
{
	if (pos >= TotalLength)
		throw ErrSeqArray("Invalid position in CIndex.");
	if (!Bits.empty())
	{
		Sum = BitRank(pos);
		Value = BitValue(pos);
		return;
	}
	if (pos < Position)
	{
		Position = 0;
		AccSum = 0;
		AccIndex = AccOffset = 0;
	}
	for (; Position < pos; )
	{
		size_t L = Lengths[AccIndex];
		size_t n = L - AccOffset;
		if ((Position + n) <= pos)
		{
			AccSum += (Values[AccIndex] * n);
			AccIndex ++; AccOffset = 0;
		} else {
			n = pos - Position;
			AccSum += (Values[AccIndex] * n);
			AccOffset += n;
		}
		Position += n;
	}
	Sum = AccSum;
	Value = Values[AccIndex];
}

SEXP CIndex::GetLen_Sel(const C_BOOL sel[])
{
	int st, cnt;
	vector<C_BOOL> var_sel;
	return GetLen_Sel(sel, st, cnt, var_sel);
}

SEXP CIndex::GetLen_Sel(const C_BOOL sel[], int &out_var_start,
	int &out_var_count, vector<C_BOOL> &out_var_sel)
{
	size_t n;
	const C_BOOL *p = (C_BOOL *)vec_i8_cnt_nonzero_ptr((const int8_t *)sel,
		TotalLength, &n);
	SEXP ans = NEW_INTEGER(n);
	out_var_start = 0;
	out_var_count = 0;
	out_var_sel.clear();
	if (n <= 0) return ans;

	int *pAns = INTEGER(ans);
	// the selected variants are in [start, end)
	const size_t start = p - sel;
	size_t end = TotalLength;
	while (!sel[end-1]) end--;

	if (!Bits.empty())
	{
		out_var_start = BitRank(start);
		out_var_count = BitRank(end-1) + BitValue(end-1) - out_var_start;
		out_var_sel.resize(out_var_count, FALSE);
		if (out_var_count <= 0)
		{
			memset(pAns, 0, sizeof(int)*n);
			return ans;
		}
		// 64 variants each time; the values before 'start' are not selected,
		//     so 'off' could be negative at the beginning
		C_BOOL *const pB = &out_var_sel[0];
		C_Int64 off = BitRank(start & ~size_t(63)) - out_var_start;
		for (size_t i=start & ~size_t(63); i < end; i+=64)
		{
			const C_UInt64 w = Bits[i >> 6];
			C_UInt64 s = bit_pack(sel + i, (end - i < 64) ? (end - i) : 64);
			const int nw = POPCNT_U64(w);
			if (s == ~C_UInt64(0))
			{
				// all of 64 variants are selected
				for (int j=0; j < 64; j++) pAns[j] = (w >> j) & 1;
				pAns += 64;
				memset(pB + off, TRUE, nw);
			} else {
				for (; s != 0; s &= s - 1)
				{
					const int j = bit_first(s);
					const int v = (w >> j) & 1;
					*pAns++ = v;
					if (v) pB[off + POPCNT_U64(w & ((C_UInt64(1) << j) - 1))] = TRUE;
				}
			}
			off += nw;
		}
	} else {
		// find the run with the first selected variant
		const int *pV = &Values[0];
		const C_UInt32 *pL = &Lengths[0];
		size_t ed = *pL;  // the end of the current run
		C_Int64 sum = 0;
		while (ed <= start)
		{
			sum += C_Int64(*pL) * (*pV);
			pV ++; pL ++; ed += *pL;
		}
		out_var_start = sum + C_Int64(start - (ed - *pL)) * (*pV);
		// get the total length
		C_Int64 cnt = 0;
		{
			const int *v = pV;
			const C_UInt32 *l = pL;
			for (size_t i=start, e=ed; i < end; )
			{
				const size_t k = (e < end) ? e : end;
				cnt += C_Int64(k - i) * (*v);
				i = k;
				if (i < end) { v ++; l ++; e += *l; }
			}
		}
		out_var_count = cnt;
		out_var_sel.resize(cnt, TRUE);
		C_BOOL *pB = (cnt > 0) ? &out_var_sel[0] : NULL;
		// for each run
		for (size_t i=start; i < end; )
		{
			const int v = *pV;
			const size_t k = (ed < end) ? ed : end, m = k - i;
			const C_BOOL *s = sel + i;
			if (v <= 1)
			{
				// the selection of values is the selection of variants if v=1
				if (v == 1) { memcpy(pB, s, m); pB += m; }
				for (size_t c=vec_i8_cnt_nonzero((const int8_t*)s, m); c > 0; c--)
					*pAns++ = v;
			} else {
				for (size_t j=0; j < m; j++, pB+=v)
				{
					if (s[j])
						*pAns++ = v;
					else
						memset(pB, FALSE, v);
				}
			}
			i = k;
			if (i < end) { pV ++; pL ++; ed += *pL; }
		}
	}

	return ans;
}



// ===========================================================

CGenoIndex::CGenoIndex()
{
	TotalLength = 0;
}

void CGenoIndex::Init(PdContainer Obj, const char *varname)
{
	Values.clear();
	Lengths.clear();
	TotalLength = 0;  // still empty if the reading fails
	int Buffer[65536];
	C_Int64 n = GDS_Array_GetTotalCount(Obj);
	if (n > INT_MAX)
		throw ErrSeqArray("Invalid dimension in CIndex.");

	CdIterator it;
	GDS_Iter_GetStart(Obj, &it);
	const size_t total = n;
	C_UInt16 last = 0xFFFF;
	C_UInt32 repeat = 0;

	while (n > 0)
	{
		ssize_t m = (n <= 65536) ? n : 65536;
		GDS_Iter_RData(&it, Buffer, m, svInt32);
		n -= m;
		for (const int *p = Buffer; m > 0; m--)
		{
			if (*p < 0)
				throw ErrSeqArray(ERR_INDEX_VALUE, varname ? varname : "index");
			const C_UInt16 v = *p++;
			if (v == last)
			{
				repeat ++;
			} else {
				if (repeat > 0)
				{
					Values.push_back(last);
					Lengths.push_back(repeat);					
				}
				last = v; repeat = 1;
			}
		}
	}

	if (repeat > 0)
	{
		Values.push_back(last);
		Lengths.push_back(repeat);					
	}

	TotalLength = total;
	_Cursor = TCursor();
}

void CGenoIndex::GetInfo(size_t pos, C_Int64 &Sum, C_UInt8 &Value,
	TCursor &cur) const
{
	if (pos >= TotalLength)
		throw ErrSeqArray("Invalid position in CIndex.");
	if (pos < cur.Position) cur = TCursor();
	for (; cur.Position < pos; )
	{
		size_t L = Lengths[cur.AccIndex];
		size_t n = L - cur.AccOffset;
		if ((cur.Position + n) <= pos)
		{
			cur.AccSum += (Values[cur.AccIndex] * n);
			cur.AccIndex ++; cur.AccOffset = 0;
		} else {
			n = pos - cur.Position;
			cur.AccSum += (Values[cur.AccIndex] * n);
			cur.AccOffset += n;
		}
		cur.Position += n;
	}
	Sum = cur.AccSum;
	Value = Values[cur.AccIndex] & 0x0F;
}



// ===========================================================
// Chromosome Indexing
// ===========================================================

CChromIndex::CChromIndex() { }

void CChromIndex::AddChrom(PdGDSFolder Root)
{
	static const char *WARN_MSG =
		"Warning: @chrom_rle_val and @chrom_rle_len are not correct, "
		"please call 'seqOptimize(..., target='chromosome') to update "
		"the chromosome indexing.";

	PdAbstractArray varVariant = GDS_Node_Path(Root, "variant.id", TRUE);
	C_Int32 NumVariant = GDS_Array_GetTotalCount(varVariant);

	PdAbstractArray varChrom = GDS_Node_Path(Root, "chromosome", TRUE);
	C_Int32 NumChrom = GDS_Array_GetTotalCount(varChrom);

	if ((GDS_Array_DimCnt(varChrom) != 1) || (NumVariant != NumChrom))
		throw ErrSeqArray("Invalid dimension of 'chromosome'.");
	if (NumChrom <= 0) return;

	// initialize Map and RleChr
	Map.clear();
	RleChr.Clear();

	// check whether RLE representation of chromosome
	PdAbstractArray rle_val = GDS_Node_Path(Root, "@chrom_rle_val", FALSE);
	PdAbstractArray rle_len = GDS_Node_Path(Root, "@chrom_rle_len", FALSE);
	if (rle_val && rle_len)
	{
		C_Int32 n1 = GDS_Array_GetTotalCount(rle_val);
		C_Int32 n2 = GDS_Array_GetTotalCount(rle_len);
		if (GDS_Array_DimCnt(rle_val)==1 && GDS_Array_DimCnt(rle_len)==1 &&
			(n1 == n2))
		{
			vector<string> val(n1);
			vector<C_Int32> len(n1);
			C_Int32 idx = 0;
			GDS_Array_ReadData(rle_val, &idx, &n1, &val[0], svStrUTF8);
			GDS_Array_ReadData(rle_len, &idx, &n1, &len[0], svInt32);
			GDS_Node_Unload(rle_val);
			GDS_Node_Unload(rle_len);

			int ntot = 0;
			for (int i=0; i < n1; i++) ntot += len[i];
			if (ntot == NumVariant)
			{
				TRange rng;
				rng.Start = 0;
				for (int i=0; i < n1; i++)
				{
					rng.Length = len[i];
					Map[val[i]].push_back(rng);
					rng.Start += rng.Length;
					RleChr.Add(val[i], len[i]);
				}
				RleChr.Init();
				return;
			} else
				throw ErrSeqArray(WARN_MSG);
		} else {
			// GDS_Node_Unload(rle_val);
			// GDS_Node_Unload(rle_len);
			throw ErrSeqArray(WARN_MSG);
		}
	} else if (rle_val || rle_len)
	{
		// if (rle_val) GDS_Node_Unload(rle_val);
		// if (rle_len) GDS_Node_Unload(rle_len);
		throw ErrSeqArray(WARN_MSG);
	}

	// no stored RLE representation

	C_Int32 idx=0, len=1;
	string last;
	GDS_Array_ReadData(varChrom, &idx, &len, &last, svStrUTF8);
	idx ++;

	TRange rng;
	rng.Start = 0; rng.Length = 1;
	const C_Int32 NMAX = 8192;
	string txt[NMAX];

	while (idx < NumChrom)
	{
		len = NumChrom - idx;
		if (len > NMAX) len = NMAX;
		GDS_Array_ReadData(varChrom, &idx, &len, &txt, svStrUTF8);
		for (int i=0; i < len; i++)
		{
			if (txt[i] == last)
			{
				rng.Length ++;
			} else {
				Map[last].push_back(rng);
				RleChr.Add(last, rng.Length);
				last = string(txt[i].begin(), txt[i].end());
				rng.Start = idx + i;
				rng.Length = 1;
			}
		}
		idx += len;
	}

	Map[last].push_back(rng);
	RleChr.Add(last, rng.Length);
	RleChr.Init();
}

void CChromIndex::Clear()
{
	Map.clear();
}

size_t CChromIndex::RangeTotalLength(const TRangeList &RngList)
{
	size_t ans = 0;
	vector<TRange>::const_iterator it;
	for (it=RngList.begin(); it != RngList.end(); it ++)
		ans += it->Length;
	return ans;
}



// ===========================================================
// Genomic Range Set
// ===========================================================

bool CRangeSet::less_range::operator()(const TRange &lhs, const TRange &rhs) const
{
	// -1 for two possible adjacent regions
	return (lhs.End < rhs.Start-1);
}

void CRangeSet::Clear()
{
	_RangeSet.clear();
}

void CRangeSet::AddRange(int start, int end)
{
	if (end < start) end = start;
	TRange rng;
	rng.Start = start; rng.End = end;

	do {
		set<TRange, less_range>::iterator it = _RangeSet.find(rng);
		if (it != _RangeSet.end())
		{
			if ((rng.Start < it->Start) || (rng.End > it->End))
			{
				if (rng.Start > it->Start) rng.Start = it->Start;
				if (rng.End < it->End) rng.End = it->End;
				_RangeSet.erase(it);
			} else
				break;
		} else {
			_RangeSet.insert(rng);
			break;
		}
	} while (1);
}

bool CRangeSet::IsIncluded(int point)
{
	TRange rng;
	rng.Start = rng.End = point;
	set<TRange, less_range>::iterator p = _RangeSet.find(rng);
	return (p != _RangeSet.end()) && (p->Start <= point) && (point <= p->End);
}

void CRangeSet::GetRanges(int Start[], int End[])
{
	set<TRange, less_range>::const_iterator it = _RangeSet.begin();
	for (size_t n=_RangeSet.size(); n > 0; n--, it++)
	{
		*Start++ = it->Start;
		*End++   = it->End;
	}
}



// ===========================================================
// SeqArray GDS file information
// ===========================================================

// pack n bytes (FALSE or non-zero) to bits: byte i of src is stored in bit
//     (i % 8) of dst[i / 8], and dst has (n+7)/8 bytes with zero padding bits
static void pack_bits(const C_BOOL *src, size_t n, C_UInt8 *dst)
{
	for (; n >= 8; n -= 8, src += 8)
	{
		*dst++ = (src[0] != 0) | ((src[1] != 0) << 1) | ((src[2] != 0) << 2) |
			((src[3] != 0) << 3) | ((src[4] != 0) << 4) | ((src[5] != 0) << 5) |
			((src[6] != 0) << 6) | ((src[7] != 0) << 7);
	}
	if (n > 0)
	{
		C_UInt8 b = 0;
		for (size_t i=0; i < n; i++)
			if (src[i] != 0) b |= (1 << i);
		*dst = b;
	}
}

// unpack n bits (see pack_bits) to n bytes of TRUE or FALSE
static void unpack_bits(const C_UInt8 *src, size_t n, C_BOOL *dst)
{
	for (; n >= 8; n -= 8, dst += 8)
	{
		C_UInt8 b = *src++;
		dst[0] = b & 0x01; dst[1] = (b >> 1) & 0x01;
		dst[2] = (b >> 2) & 0x01; dst[3] = (b >> 3) & 0x01;
		dst[4] = (b >> 4) & 0x01; dst[5] = (b >> 5) & 0x01;
		dst[6] = (b >> 6) & 0x01; dst[7] = (b >> 7) & 0x01;
	}
	if (n > 0)
	{
		C_UInt8 b = *src;
		for (size_t i=0; i < n; i++)
			dst[i] = (b >> i) & 0x01;
	}
}

// return the index of the first non-zero bit in [start, n) of a bit vector
//     (see pack_bits), or n if there is no non-zero bit
static size_t find_true_bit(const C_UInt8 *bits, size_t start, size_t n)
{
	size_t i = start;
	while (i < n)
	{
		C_UInt8 b = bits[i >> 3] >> (i & 0x07);
		if (b)
		{
			while (!(b & 0x01)) { b >>= 1; i++; }
			return (i < n) ? i : n;
		}
		i = (i | 0x07) + 1;  // the first bit of the next byte
	}
	return n;
}


// the value of TSelection::_pSample or _pVariant when packed in bit vectors
static C_BOOL *const SEL_PACKED = (C_BOOL*)1;

TSelection::TSelection(CFileInfo &File)
{
	Link = NULL;
	if (File.Ploidy() <= 0)
		throw ErrSeqArray("Unable to determine ploidy.");
	numPloidy = File.Ploidy();
	numSamp = File.SampleNum();
	numVar = File.VariantNum();
	// all selected, and the arrays are allocated when they are needed
	_pSample = _pVariant = NULL;
	pFlagGenoSel = NULL;
	varTrueNum = -1; varStart = varEnd = 0;
}

TSelection::~TSelection()
{
	if (_pSample != SEL_PACKED) delete[] _pSample;
	if (_pVariant != SEL_PACKED) delete[] _pVariant;
	_pSample = _pVariant = NULL;
	ClearStructSample();
	Link = NULL;
}

C_BOOL *TSelection::pSample()
{
	if (!_pSample)
	{
		_pSample = new C_BOOL[numSamp];
		memset(_pSample, TRUE, numSamp);
	}
	return _pSample;
}

C_BOOL *TSelection::pVariant()
{
	if (!_pVariant)
	{
		_pVariant = new C_BOOL[numVar];
		memset(_pVariant, TRUE, numVar);
	}
	return _pVariant;
}

void TSelection::SelectAllSample()
{
	// the allocated array is kept, since it might be used by other objects
	if (_pSample) memset(_pSample, TRUE, numSamp);
}

void TSelection::SelectAllVariant()
{
	// the allocated array is kept, since it might be used by other objects
	if (_pVariant) memset(_pVariant, TRUE, numVar);
}

TSelection::TSampStruct *TSelection::GetStructSample()
{
	// the block size considered in the block reading
	static ptrdiff_t block_size = 512;
	// the sample selection
	C_BOOL *const pSamp = pSample();

	if (!pFlagGenoSel)
	{
		const size_t SIZE = numSamp * numPloidy;
		pFlagGenoSel = new C_BOOL[SIZE];  // set the output
		C_BOOL *p = pFlagGenoSel, *s = pSamp;
		memset(p, TRUE, SIZE);
		for (size_t n=numSamp; n > 0; n--)
		{
			if (*s++ == FALSE)
			{
				for (size_t m=numPloidy; m > 0; m--) *p++ = FALSE;
			} else {
				p += numPloidy;
			}
		}
	}

	if (pSampList.empty())
	{
		TSampStruct ss, last;
		last.length = last.offset = 0; last.sel = NULL;
		C_BOOL *pSt = pSamp, *pEnd = pSamp + numSamp;
		// find the first TRUE
		while (pSt<pEnd && !*pSt) pSt++;
		// for-loop all TRUE blocks
		for (; pSt < pEnd; )
		{
			// find the last TRUE of the TRUE block
			C_BOOL *pE = pSt;
			while (pE<pEnd && *pE) pE++;
			// find the first TRUE of the next TRUE block
			C_BOOL *pSt2 = pE;
			while (pSt2<pEnd && !*pSt2) pSt2++;
			//
			if (pE-pSt >= block_size)
			{
				// TRUE block: long enough
				if (last.length > 0)
				{
					pSampList.push_back(last);
					last.length = 0;
				}
				ss.length = (pE - pSt) * numPloidy;
				ss.offset = (pSt - pSamp) * numPloidy;
				ss.sel = NULL;
				pSampList.push_back(ss);
			} else if (pSt2-pE >= block_size)
			{
				// TRUE block: short, but far away from the next TRUE block
				if (last.length > 0)
				{
					// merge with the last block
					last.length = (pE - pSamp) * numPloidy - last.offset;
					if (!last.sel)
						last.sel = pFlagGenoSel + last.offset;
					pSampList.push_back(last);
					last.length = 0;
				} else {
					ss.length = (pE - pSt) * numPloidy;
					ss.offset = (pSt - pSamp) * numPloidy;
					ss.sel = NULL;
					pSampList.push_back(ss);
				}
			} else {
				// sparse
				if (last.length > 0)
				{
					// merge with the last block
					last.length = (pE - pSamp) * numPloidy - last.offset;
					if (!last.sel)
						last.sel = pFlagGenoSel + last.offset;
				} else {
					last.length = (pE - pSt) * numPloidy;
					last.offset = (pSt - pSamp) * numPloidy;
					last.sel = NULL;
				}
			}
			// at last
			pSt = pSt2;
		}

		// the ending one
		if (last.length > 0)
			pSampList.push_back(last);
		ss.length = ss.offset = 0; ss.sel = NULL;
		pSampList.push_back(ss);
	}

	{
		// check
		ssize_t num = 0;
		TSampStruct *p = &pSampList[0];
		for (; p->length > 0; p++)
		{
			if (p->sel)
				num += GetNumOfTRUE(p->sel, p->length);
			else
				num += p->length;
		}
		ssize_t num_samp = GetNumOfTRUE(pSamp, numSamp);
		if (num_samp*int(numPloidy) != num)
			throw ErrSeqArray("Internal error when preparing structure for selected samples, please email to zhengxwen@gmail.com.");
	}

	return &pSampList[0];
}

void TSelection::ClearStructSample()
{
	if (pFlagGenoSel)
	{
		delete[] pFlagGenoSel;
		pFlagGenoSel = NULL;
	}
	pSampList.clear();
}

void TSelection::GetStructVariant()
{
	if (varTrueNum < 0)
	{
		if (!_pVariant)
		{
			// all variants are selected
			varStart = 0; varEnd = varTrueNum = numVar;
			return;
		}
		C_BOOL *end = _pVariant + numVar;
		C_BOOL *p = VEC_BOOL_FIND_TRUE(_pVariant, end);
		varStart = p - _pVariant;
		C_BOOL *last = end - 1;
		size_t num = 0;
		for (; p < end; p++)
			if (*p) { num++; last = p; }
		varTrueNum = num;
		varEnd = last + 1 - _pVariant;
	}
}

void TSelection::ClearSelectVariant()
{
	if ((varTrueNum < 0) || !_pVariant)
	{
		memset(pVariant(), 0, numVar);
	} else {
		memset(_pVariant+varStart, 0, varEnd-varStart);
	}
	varTrueNum = varStart = varEnd = 0;
}

void TSelection::ClearStructVariant()
{
	varTrueNum = -1;
	varStart = varEnd = 0;
}

void TSelection::Pack()
{
	// NULL (all selected) is kept, only the allocated arrays are packed
	const bool ps = _pSample && (_pSample != SEL_PACKED);
	const bool pv = _pVariant && (_pVariant != SEL_PACKED);
	// allocate first, so nothing is changed if it fails
	if (ps) bitSample.resize((numSamp + 7) / 8);
	if (pv) bitVariant.resize((numVar + 7) / 8);
	if (ps)
	{
		pack_bits(_pSample, numSamp, bitSample.data());
		delete[] _pSample; _pSample = SEL_PACKED;
	}
	if (pv)
	{
		pack_bits(_pVariant, numVar, bitVariant.data());
		delete[] _pVariant; _pVariant = SEL_PACKED;
	}
}

void TSelection::Unpack()
{
	// allocate first, so nothing is changed if it fails
	C_BOOL *s = NULL, *v = NULL;
	if (_pSample == SEL_PACKED)
		s = new C_BOOL[numSamp];
	if (_pVariant == SEL_PACKED)
	{
		try {
			v = new C_BOOL[numVar];
		} catch (...) {
			delete[] s; throw;
		}
	}
	// release the memory of bit vectors after unpacking
	if (s)
	{
		unpack_bits(bitSample.data(), numSamp, s);
		_pSample = s;
		vector<C_UInt8>().swap(bitSample);
	}
	if (v)
	{
		unpack_bits(bitVariant.data(), numVar, v);
		_pVariant = v;
		vector<C_UInt8>().swap(bitVariant);
	}
}

size_t TSelection::NextSelVariant(size_t start) const
{
	if (!_pVariant)  // all variants are selected
		return (start < numVar) ? start : numVar;
	if (_pVariant != SEL_PACKED)
		throw ErrSeqArray("Internal error: the selection is not packed.");
	return find_true_bit(bitVariant.data(), start, numVar);
}

// TVarMap

static const char *ERR_DIM = "Invalid dimension of '%s'.";
static const char *ERR_FILE_ROOT = "CFileInfo::FileRoot should be initialized.";

TVarMap::TVarMap()
{
	Obj = NULL; ObjID = 0;
	NDim = 0;
	memset(Dim, 0, sizeof(Dim));
	Func = NULL;
	IsBit1 = false;
}

void TVarMap::Init(CFileInfo &file, const string &varnm, TFunction fc)
{
	Name = varnm;
	get_obj(file, varnm);
	NDim = GDS_Array_DimCnt(Obj);
	if (NDim > 4)
		throw ErrSeqArray(ERR_DIM, varnm.c_str());
	GDS_Array_GetDim(Obj, Dim, 4);
	Func = fc;
}

void TVarMap::InitWtIndex(CFileInfo &file, const string &varnm, TFunction fc,
	int num_thread)
{
	Name = varnm;
	get_obj(file, varnm);
	NDim = GDS_Array_DimCnt(Obj);
	if (NDim > 4)
		throw ErrSeqArray(ERR_DIM, varnm.c_str());
	GDS_Array_GetDim(Obj, Dim, 4);
	Func = fc;
	// indexing if possible
	string idx_name = GDS_PATH_PREFIX(varnm, '@');
	PdAbstractArray N = file.GetObj(idx_name.c_str(), FALSE);
	if (N)
	{
		Index.Init(N, idx_name.c_str(), num_thread);
		GDS_Node_Unload(N);
		// the values in a damaged index could be huge, and then the reading uses
		//     a huge amount of memory
		if (Index.ValLenSum() != Dim[0])
		{
			throw ErrSeqArray(ERR_INDEX_SUM, idx_name.c_str(), varnm.c_str(),
				(long long)Index.ValLenSum(), (int)Dim[0]);
		}
	} else
		Index.InitOne(file._VariantNum);
}

void TVarMap::get_obj(CFileInfo &file, const string &varnm)
{
	PdGDSObj node;
	int node_id;
	GDS_Node_Load(NULL, -1, varnm.c_str(), file._File, &node, &node_id);
	Obj = node; ObjID = node_id;
	// set IsBool
	char classname[32] = { 0 };
	GDS_Node_GetClassName(Obj, classname, sizeof(classname));
	IsBit1 = (strcmp(classname, "dBit1") == 0);
}

// CPositionCache

/// the maximum number of positions in CPositionCache
static const C_Int32 POS_CACHE_SIZE = 65536*2;

const C_Int32 CPositionCache::CHUNK_SIZE = POS_CACHE_SIZE;

CPositionCache::CPositionCache()
{
	_Node = NULL;
	_NumVariant = _Start = _End = 0;
}

void CPositionCache::Reset(PdAbstractArray node, C_Int32 num_variant)
{
	_Node = node;
	_NumVariant = num_variant;
	_Start = _End = 0;
	vector<C_Int32>().swap(_Buffer);
	_MinMax.clear();
}

void CPositionCache::Read(C_Int32 start, C_Int32 len, const C_BOOL *sel,
	C_Int32 *out)
{
	if (len <= 0) return;
	if (len > POS_CACHE_SIZE)
	{
		// more than the cache size, slide the window forward over the selected
		//     variants, so the GDS node is read forward and a gap is skipped
		//     by seeking (no decompression of the unselected blocks)
		for (; len > 0; len--, start++)
			if (*sel++) *out++ = (*this)[start];
	} else {
		const C_Int32 *p = Positions(start, start + len);
		for (; len > 0; len--, p++)
			if (*sel++) *out++ = *p;
	}
}

bool CPositionCache::RangeOverlap(const vector<int> &rs, const vector<int> &re,
	const TMinMax &mm, size_t &k)
{
	// the ranges are sorted and not overlapping
	k = std::lower_bound(re.begin(), re.end(), mm.Min) - re.begin();
	return (k < re.size()) && (rs[k] <= mm.Max);
}

void CPositionCache::RangePiece(const C_Int32 *p, C_Int32 st, C_Int32 ed,
	const TMinMax &mm, const vector<int> &rs, const vector<int> &re, size_t k,
	CRangeSet &rng, const C_BOOL *sel, C_BOOL *flag)
{
	const size_t nrng = rs.size();
	if (mm.Sorted)
	{
		// positions in ascending order, move forward along the positions and
		//     the ranges together (sorted and not overlapping), the positions
		//     in each range are found by binary search
		const C_Int32 *pe = p + (ed - st), *pp = p;
		for (; (k < nrng) && (pp < pe); k++)
		{
			pp = std::lower_bound(pp, pe, rs[k]);
			const C_Int32 *q = std::upper_bound(pp, pe, re[k]);
			for (C_Int32 i=st+(pp-p); pp < q; pp++, i++)
				if (!sel || sel[i]) flag[i] = TRUE;
		}
	} else if (nrng == 1)
	{
		// only one range, optimized for this situation
		const int r1 = rs[0], r2 = re[0];
		for (C_Int32 i=st; i < ed; i++, p++)
			if ((!sel || sel[i]) && (r1 <= *p) && (*p <= r2))
				flag[i] = TRUE;
	} else {
		for (C_Int32 i=st; i < ed; i++, p++)
			if ((!sel || sel[i]) && rng.IsIncluded(*p))
				flag[i] = TRUE;
	}
}

void CPositionCache::FindInRange(C_Int32 start, C_Int32 end, CRangeSet &rng,
	const C_BOOL *sel, C_BOOL *flag)
{
	if ((start >= end) || (rng.Size() <= 0)) return;
	const size_t nrng = rng.Size();
	vector<int> rs(nrng), re(nrng);
	rng.GetRanges(&rs[0], &re[0]);
	while (start < end)
	{
		// the variants in [start, ed) are in the same chunk
		const C_Int32 cst = (start / POS_CACHE_SIZE) * POS_CACHE_SIZE;
		const C_Int32 ed = (end - cst > POS_CACHE_SIZE) ?
			(cst + POS_CACHE_SIZE) : end;
		// whether a range overlaps [minimum, maximum] of the variants, and
		//     there is a selected variant
		const TMinMax &mm = MinMax(start, ed);
		size_t k;
		if (RangeOverlap(rs, re, mm, k) && (!sel ||
			(VEC_BOOL_FIND_TRUE(sel + start, sel + ed) < sel + ed)))
		{
			RangePiece(Positions(start, ed), start, ed, mm, rs, re, k, rng, sel,
				flag);
		}
		start = ed;
	}
}

struct CPositionCache::TRangeParam
{
	vector<int> rs, re;     ///< the ranges
	CRangeSet *rng;         ///< the ranges
	const C_BOOL *sel;      ///< the selection of variants, or NULL
	C_BOOL *flag;           ///< the output
	int nthread;            ///< the number of threads
	vector<TPiece> pieces;  ///< the pieces to be read
};

void CPositionCache::RangeThread(PdAbstractArray node, int i, void *param)
{
	TRangeParam &pm = *(TRangeParam*)param;
	const C_Int64 n = pm.pieces.size();
	vector<C_Int32> buf(POS_CACHE_SIZE);
	for (C_Int64 j=n*i/pm.nthread, je=n*(i+1)/pm.nthread; j < je; j++)
	{
		TPiece &v = pm.pieces[j];
		C_Int32 st = v.Start, len = v.End - v.Start;
		GDS_Array_ReadData(node, &st, &len, &buf[0], svInt32);
		if (v.MM.End != v.End)
			GetMinMax(&buf[0], v.Start, v.End, v.MM);
		size_t k;
		if (RangeOverlap(pm.rs, pm.re, v.MM, k))
		{
			RangePiece(&buf[0], v.Start, v.End, v.MM, pm.rs, pm.re, k, *pm.rng,
				pm.sel, pm.flag);
		}
	}
}

void CPositionCache::GetPieces(const CChromIndex::TRangeList &run,
	const C_BOOL *sel, vector<TPiece> &pieces) const
{
	for (size_t i=0; i < run.size(); i++)
	{
		C_Int32 start = run[i].Start;
		const C_Int32 end = start + run[i].Length;
		while (start < end)
		{
			const C_Int32 cst = (start / POS_CACHE_SIZE) * POS_CACHE_SIZE;
			TPiece v;
			v.Start = start;
			v.End = (end - cst > POS_CACHE_SIZE) ? (cst + POS_CACHE_SIZE) : end;
			start = v.End;
			if (sel && (VEC_BOOL_FIND_TRUE(sel + v.Start, sel + v.End) >=
				sel + v.End)) continue;
			v.MM.End = 0;  // unknown
			map<C_Int32, TMinMax>::const_iterator it = _MinMax.find(v.Start);
			if ((it != _MinMax.end()) && (it->second.End == v.End))
				v.MM = it->second;
			pieces.push_back(v);
		}
	}
}

void CPositionCache::SetMinMax(const vector<TPiece> &pieces)
{
	for (size_t i=0; i < pieces.size(); i++)
		_MinMax[pieces[i].Start] = pieces[i].MM;
}

void CPositionCache::FindInRangeThread(const CChromIndex::TRangeList &run,
	CRangeSet &rng, const C_BOOL *sel, C_BOOL *flag, int num_thread)
{
	const size_t nrng = rng.Size();
	if (nrng <= 0) return;
	TRangeParam pm;
	pm.rs.resize(nrng); pm.re.resize(nrng);
	rng.GetRanges(&pm.rs[0], &pm.re[0]);
	pm.rng = &rng; pm.sel = sel; pm.flag = flag;
	// the pieces which can not be skipped
	vector<TPiece> lst;
	GetPieces(run, sel, lst);
	for (size_t i=0; i < lst.size(); i++)
	{
		size_t k;
		if ((lst[i].MM.End == 0) || RangeOverlap(pm.rs, pm.re, lst[i].MM, k))
			pm.pieces.push_back(lst[i]);
	}
	// at least one piece for each thread
	const int n = pm.pieces.size();
	if (n <= 0) return;
	CThreadNodes nodes(_Node, (num_thread < n) ? num_thread : n, true);
	pm.nthread = nodes.NumThread();
	nodes.Run(RangeThread, &pm);
	SetMinMax(pm.pieces);
}

void CPositionCache::FindMatch(C_Int32 start, C_Int32 end, const int q[],
	size_t nq, const C_BOOL *sel, vector<int> &idx, vector<int> &pos)
{
	const int *const qe = q + nq;
	while (start < end)
	{
		// the variants in [start, ed) are in the same chunk
		const C_Int32 cst = (start / POS_CACHE_SIZE) * POS_CACHE_SIZE;
		const C_Int32 ed = (end - cst > POS_CACHE_SIZE) ?
			(cst + POS_CACHE_SIZE) : end;
		// skip without reading if there is no selected variant
		if (!sel || (VEC_BOOL_FIND_TRUE(sel + start, sel + ed) < sel + ed))
		{
			// skip if no query position in [minimum, maximum] of the variants
			const TMinMax &mm = MinMax(start, ed);
			const int *k = std::lower_bound(q, qe, mm.Min);
			if ((k < qe) && (*k <= mm.Max))
			{
				MatchPiece(Positions(start, ed), start, ed, mm, k, qe, sel,
					idx, pos);
			}
		}
		start = ed;
	}
}

void CPositionCache::MatchPiece(const C_Int32 *p, C_Int32 st, C_Int32 ed,
	const TMinMax &mm, const int *q, const int *qe, const C_BOOL *sel,
	vector<int> &idx, vector<int> &pos)
{
	const C_Int32 *const pe = p + (ed - st);
	if (mm.Sorted)
	{
		// move forward along the positions and the query positions
		for (C_Int32 i=st; p < pe; p++, i++)
		{
			while ((q < qe) && (*q < *p)) q++;
			if (q >= qe) break;
			if ((*q == *p) && (!sel || sel[i]))
			{
				idx.push_back(i + 1); pos.push_back(*p);
			}
		}
	} else {
		for (C_Int32 i=st; p < pe; p++, i++)
		{
			if ((!sel || sel[i]) && std::binary_search(q, qe, *p))
			{
				idx.push_back(i + 1); pos.push_back(*p);
			}
		}
	}
}

struct CPositionCache::TMatchParam
{
	const int *q, *qe;      ///< the query positions
	const C_BOOL *sel;      ///< the selection of variants, or NULL
	int nthread;            ///< the number of threads
	vector<TPiece> pieces;  ///< the pieces to be read
	vector< vector<int> > *idx, *pos;  ///< the output of each thread
};

void CPositionCache::MatchThread(PdAbstractArray node, int i, void *param)
{
	TMatchParam &pm = *(TMatchParam*)param;
	const C_Int64 n = pm.pieces.size();
	vector<C_Int32> buf(POS_CACHE_SIZE);
	for (C_Int64 k=n*i/pm.nthread, ke=n*(i+1)/pm.nthread; k < ke; k++)
	{
		TPiece &v = pm.pieces[k];
		C_Int32 st = v.Start, len = v.End - v.Start;
		GDS_Array_ReadData(node, &st, &len, &buf[0], svInt32);
		if (v.MM.End != v.End)
			GetMinMax(&buf[0], v.Start, v.End, v.MM);
		const int *q = std::lower_bound(pm.q, pm.qe, v.MM.Min);
		if ((q < pm.qe) && (*q <= v.MM.Max))
		{
			MatchPiece(&buf[0], v.Start, v.End, v.MM, q, pm.qe, pm.sel,
				(*pm.idx)[i], (*pm.pos)[i]);
		}
	}
}

void CPositionCache::FindMatchThread(const CChromIndex::TRangeList &rng,
	const int q[], size_t nq, const C_BOOL *sel, int num_thread,
	vector< vector<int> > &idx, vector< vector<int> > &pos)
{
	TMatchParam pm;
	pm.q = q; pm.qe = q + nq; pm.sel = sel;
	pm.idx = &idx; pm.pos = &pos;
	// the pieces which can not be skipped, in the same way as in FindMatch()
	vector<TPiece> lst;
	GetPieces(rng, sel, lst);
	for (size_t i=0; i < lst.size(); i++)
	{
		const TMinMax &mm = lst[i].MM;
		if (mm.End != 0)
		{
			const int *k = std::lower_bound(pm.q, pm.qe, mm.Min);
			if ((k >= pm.qe) || (*k > mm.Max)) continue;
		}
		pm.pieces.push_back(lst[i]);
	}
	// at least one piece for each thread
	const int n = pm.pieces.size();
	CThreadNodes nodes(_Node, (num_thread < n) ? num_thread : n, true);
	pm.nthread = nodes.NumThread();
	idx.resize(pm.nthread); pos.resize(pm.nthread);
	nodes.Run(MatchThread, &pm);
	// keep the minimum and maximum positions
	SetMinMax(pm.pieces);
}

void CPositionCache::Load(C_Int32 st, C_Int32 ed)
{
	if (!_Node)
		throw ErrSeqArray("CPositionCache should be initialized.");
	if ((st < 0) || (st >= ed) || (ed > _NumVariant) ||
			(ed - st > POS_CACHE_SIZE))
		throw ErrSeqArray("Invalid variant index in reading positions.");
	// the new window is [st, new_end): read ahead up to the cache size if the
	//     variants are accessed forward, otherwise (e.g., a random access)
	//     only read the requested positions
	C_Int32 new_end = ed;
	if ((_Start < _End) && (_Start <= st) && (st - _End <= POS_CACHE_SIZE))
	{
		new_end = (_NumVariant - st > POS_CACHE_SIZE) ?
			(st + POS_CACHE_SIZE) : _NumVariant;
	}
	if (_Buffer.empty())
	{
		_Buffer.resize((_NumVariant > POS_CACHE_SIZE) ?
			POS_CACHE_SIZE : _NumVariant);
	}
	// keep the cached positions from 'st', so that the node is read forward
	C_Int32 keep = 0;
	if ((_Start <= st) && (st < _End))
	{
		keep = _End - st;
		memmove(&_Buffer[0], &_Buffer[st - _Start], sizeof(C_Int32)*keep);
	}
	_Start = _End = 0;  // invalid in case of a failure in reading
	C_Int32 rd_st = st + keep, rd_len = new_end - rd_st;
	if (rd_len > 0)
		GDS_Array_ReadData(_Node, &rd_st, &rd_len, &_Buffer[keep], svInt32);
	_Start = st; _End = new_end;
}

const C_Int32 *CPositionCache::Positions(C_Int32 st, C_Int32 ed)
{
	if ((st < _Start) || (ed > _End))
		Load(st, ed);
	return &_Buffer[st - _Start];
}

const CPositionCache::TMinMax &CPositionCache::MinMax(C_Int32 st, C_Int32 ed)
{
	TMinMax &v = _MinMax[st];  // End = 0 if it is new
	if (v.End != ed)
	{
		v.End = 0;  // invalid in case of a failure in reading
		GetMinMax(Positions(st, ed), st, ed, v);
	}
	return v;
}

void CPositionCache::GetMinMax(const C_Int32 *p, C_Int32 st, C_Int32 ed,
	TMinMax &v)
{
	C_Int32 v1 = p[0], v2 = p[0];
	bool sorted = true;
	for (C_Int32 i=1, n=ed-st; i < n; i++)
	{
		if (p[i] < v1) v1 = p[i];
		if (p[i] > v2) v2 = p[i];
		if (p[i] < p[i-1]) sorted = false;
	}
	v.Min = v1; v.Max = v2; v.Sorted = sorted; v.End = ed;
}


// CFileInfo

CFileInfo::CFileInfo(PdGDSFolder root)
{
	_File = NULL; _Root = NULL;
	_SelList = NULL;
	_SampleNum = _VariantNum = 0;
	ResetRoot(root);
}

CFileInfo::~CFileInfo()
{
	_File = NULL; _Root = NULL;
	_SampleNum = _VariantNum = 0;
	clear_selection();
}

void CFileInfo::clear_selection()
{
	for (TSelection *p=_SelList; p != NULL; )
	{
		TSelection *n = p;
		p = p->Link;
		delete n;
	}
	_SelList = NULL;
}

void CFileInfo::ResetRoot(PdGDSFolder root)
{
	if (_Root != root)
	{
		// initialize
		_File = GDS_Node_File(root);
		_Root = root;
		_Chrom.Clear();
		_PosCache.Reset(NULL, 0);
		clear_selection();

		// sample.id
		PdAbstractArray Node = GDS_Node_Path(root, "sample.id", TRUE);
		C_Int64 n = GDS_Array_GetTotalCount(Node);
		if ((n < 0) || (n > 2147483647))
			throw ErrSeqArray(ERR_DIM, "sample.id");
		_SampleNum = n;

		// variant.id
		Node = GDS_Node_Path(root, "variant.id", TRUE);
		n = GDS_Array_GetTotalCount(Node);
		if ((n < 0) || (n > 2147483647))
			throw ErrSeqArray(ERR_DIM, "variant.id");
		_VariantNum = n;

		// genotypes
		_Ploidy = -1;
		Node = GDS_Node_Path(root, "genotype/data", FALSE);
		if (Node != NULL)
		{
			if (GDS_Array_DimCnt(Node) == 3)
			{
				C_Int32 DLen[3];
				GDS_Array_GetDim(Node, DLen, 3);
				_Ploidy = DLen[2];
			}
		} else
			_Ploidy = 2;

		// initialize selection
		_SelList = new TSelection(*this);
	}
}

TSelection &CFileInfo::Selection()
{
	if (!_Root)
		throw ErrSeqArray(ERR_FILE_ROOT);
	return *_SelList;
}

TSelection &CFileInfo::Push_Selection(bool init_samp, bool init_var)
{
	// all samples and variants are selected in the new selection
	TSelection *n = new TSelection(*this);
	try {
		// copy the current selection unless it is NULL (all selected)
		if (init_samp && _SelList->_pSample)
			memcpy(n->pSample(), _SelList->_pSample, _SampleNum);
		if (init_var && _SelList->_pVariant)
			memcpy(n->pVariant(), _SelList->_pVariant, _VariantNum);
		// pack the current selection into bit vectors to save memory, since
		// it is not used until popped back
		_SelList->Pack();
	} catch (...) {
		delete n; throw;
	}
	n->Link = _SelList;
	_SelList = n;
	return *n;
}

void CFileInfo::Pop_Selection()
{
	if (_SelList==NULL || _SelList->Link==NULL)
		throw ErrSeqArray("No filter can be pop up.");
	TSelection *n = _SelList;
	// unpack the previous selection before it becomes the current one
	n->Link->Unpack();
	_SelList = n->Link;
	delete n;
}

CChromIndex &CFileInfo::Chromosome()
{
	if (!_Root)
		throw ErrSeqArray(ERR_FILE_ROOT);
	if (_Chrom.Empty())
		_Chrom.AddChrom(_Root);
	return _Chrom;
}

void CFileInfo::ResetChromosome()
{
	if (!_Root)
		throw ErrSeqArray(ERR_FILE_ROOT);
	_Chrom.Clear();
}

void CFileInfo::ResetPosition()
{
	if (!_Root)
		throw ErrSeqArray(ERR_FILE_ROOT);
	_PosCache.Reset(NULL, 0);
}

PdAbstractArray CFileInfo::PositionObj()
{
	PdAbstractArray N = GetObj("position", TRUE);
	if ((GDS_Array_DimCnt(N) != 1) ||
			(GDS_Array_GetTotalCount(N) != _VariantNum))
		throw ErrSeqArray(ERR_DIM, "position");
	return N;
}

CPositionCache &CFileInfo::PositionCache()
{
	// find the node each time, and reset the cache if the node is replaced
	PdAbstractArray N = PositionObj();
	if (N != _PosCache.Node())
		_PosCache.Reset(N, _VariantNum);
	return _PosCache;
}

CGenoIndex &CFileInfo::GenoIndex()
{
	if (_GenoIndex.Empty())
	{
		const char *varname = "genotype/@data";
		PdAbstractArray N = GDS_Node_Path(_Root, varname, TRUE);
		_GenoIndex.Init(N, varname);
		GDS_Node_Unload(N);
	}
	return _GenoIndex;
}

PdAbstractArray CFileInfo::GetObj(const char *name, C_BOOL MustExist)
{
	if (!_Root)
		throw ErrSeqArray(ERR_FILE_ROOT);
	return GDS_Node_Path(_Root, name, MustExist);
}

int CFileInfo::SampleSelNum()
{
	TSelection &s = Selection();
	if (!s._pSample) return _SampleNum;  // all samples are selected
	return vec_i8_cnt_nonzero((C_Int8*)s._pSample, _SampleNum);
}

int CFileInfo::VariantSelNum()
{
	TSelection &s = Selection();
	s.GetStructVariant();
	return s.varTrueNum;
}


// ===========================================================

/// File info list
std::map<int, CFileInfo> COREARRAY_DLL_LOCAL GDSFile_ID_Info;

/// get the associated CFileInfo
COREARRAY_DLL_LOCAL CFileInfo &GetFileInfo(SEXP gdsfile)
{
	SEXP ID = RGetListElement(gdsfile, "id");
	if (Rf_isNull(ID))
		throw ErrSeqArray("Invalid gds object.");

	int id = Rf_asInteger(ID);
	PdGDSFolder root = GDS_R_SEXP2FileRoot(gdsfile);

	map<int, CFileInfo>::iterator p = GDSFile_ID_Info.find(id);
	if (p == GDSFile_ID_Info.end())
	{
		GDSFile_ID_Info[id].ResetRoot(root);
		p = GDSFile_ID_Info.find(id);
	} else {
		if (p->second.Root() != root)
			p->second.ResetRoot(root);
	}

	return p->second;
}



// ===========================================================
// GDS Variable Type
// ===========================================================

static C_BOOL ArrayTRUEs[64] = {
	1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1,
	1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1,
	1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1,
	1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1
};

CVarApply::CVarApply()
{
	fVarType = ctNone;
	MarginalStart = MarginalEnd = 0;
	MarginalSelect = NULL;
	Node = NULL;
	Position = 0;
}

CVarApply::~CVarApply()
{ }

void CVarApply::Reset()
{
	Position = MarginalStart;
	if ((MarginalEnd - MarginalStart) > 0)
		if (!MarginalSelect[MarginalStart]) Next();
}

bool CVarApply::Next()
{
	const C_BOOL *p = MarginalSelect;
	Position = VEC_BOOL_FIND_TRUE(p+Position+1, p+MarginalEnd) - p;
	return (Position < MarginalEnd);
}

C_BOOL *CVarApply::NeedTRUEs(size_t size)
{
	if (size <= sizeof(ArrayTRUEs))
	{
		return ArrayTRUEs;
	} else if (size > _TRUE.size())
	{
		_TRUE.resize(size, TRUE);
	}
	return &_TRUE[0];
}


CApply_Variant::CApply_Variant(): CVarApply()
{ }

CApply_Variant::CApply_Variant(CFileInfo &File): CVarApply()
{
	InitMarginal(File);
}

void CApply_Variant::InitMarginal(CFileInfo &File)
{
	TSelection &Sel = File.Selection();
	Sel.GetStructVariant();
	MarginalStart = Sel.varStart;
	MarginalEnd = Sel.varEnd;
	MarginalSelect = Sel.pVariant();
}


CVarApplyList::~CVarApplyList()
{
	for (iterator p = begin(); p != end(); p++)
	{
		CVarApply *v = (*p);
		*p = NULL;
		delete v;
	}
}

bool CVarApplyList::CallNext()
{
	bool has_next = true;
	for (iterator p = begin(); p != end(); p++)
	{
		if (!(*p)->Next())
			has_next = false;
	}
	return has_next;
}



// ===========================================================
// Progress object
// ===========================================================

static const int PROGRESS_BAR_CHAR_NUM = 50;
static const int PROGRESS_LINE_NUM = 10000;
static const int PROGRESS_INTERVAL_SECOND = 10;

static const double S_MIN  =  60;
static const double S_HOUR =  60 * S_MIN;
static const double S_DAY  =  24 * S_HOUR;
static const double S_YEAR = 365 * S_DAY;

COREARRAY_DLL_LOCAL const char *time_str(double s)
{
	if (R_FINITE(s))
	{
		static char buffer[64];
		if (s < S_MIN)
			snprintf(buffer, sizeof(buffer), "%.0fs", s);
		else if (s < S_HOUR)
			snprintf(buffer, sizeof(buffer), "%.1fm", s/S_MIN);
		else if (s < S_DAY)
			snprintf(buffer, sizeof(buffer), "%.1fh", s/S_HOUR);
		else if (s < S_YEAR)
			snprintf(buffer, sizeof(buffer), "%.1fd", s/S_DAY);
		else
			snprintf(buffer, sizeof(buffer), "%.1f years", s/S_YEAR);
		return buffer;
	} else
		return "---";
}

static const char *datetime_str()
{
	static char buffer[96];
	time_t rawtime;
	time(&rawtime);
	struct tm *p = localtime(&rawtime);
	snprintf(buffer, sizeof(buffer), "%04d-%02d-%02d %02d:%02d:%02d",
		p->tm_year+1900, p->tm_mon+1, p->tm_mday,
		p->tm_hour, p->tm_min, p->tm_sec);
	return buffer;
}


CProgress::CProgress(C_Int64 count, SEXP Rconn, bool verbose)
{
	vTotalCount = count;
	vCounter = 0;
	double percent;
	OutFile = NULL;
	if (Rconn && !Rf_isNull(Rconn))
		OutFile = R_GetConnection(Rconn);
	Verbose = verbose;

	if (count > 0)
	{
		int n = 100;
		if (n > count) n = count;
		if (n < 1) n = 1;
		_start = _step = (double)count / n;
		_hit = (C_Int64)(_start);
		if (vCounter > count) vCounter = count;
		percent = (double)vCounter / count;
	} else {
		_start = _step = 0;
		_hit = PROGRESS_LINE_NUM;
		percent = 0;
	}

	time_t s; time(&s);
	_start_time = _last_time = s;
	_timer.reserve(128);
	_timer.push_back(pair<double, time_t>(percent, s));

	ShowProgress();
}

CProgress::~CProgress() { }

void CProgress::Forward(C_Int64 Inc)
{
	vCounter += Inc;
	if (vTotalCount > 0 && vCounter > vTotalCount)
		vCounter = vTotalCount;
	if (vCounter >= _hit)
	{
		if (vTotalCount > 0)
		{
			while (_hit <= vCounter)
			{
				_start += _step;
				_hit = (C_Int64)(_start);
			}
			if (_hit > vTotalCount) _hit = vTotalCount;
		} else {
			while (_hit <= vCounter) _hit += PROGRESS_LINE_NUM;
		}
		ShowProgress();
	}
}

static bool file_exists(const string &fname)
{
	struct stat sb;
	return (stat(fname.c_str(), &sb) == 0);
}

static bool if_show_idx_cnt(int &idx, int &cnt)
{
	if (R_Block_Count > 0)
	{
		idx = R_Block_Index;
		cnt = R_Block_Count;
	} else if (R_Process_Count && R_Process_Index && (*R_Process_Count>0))
	{
		idx = *R_Process_Index;
		cnt = *R_Process_Count;
	} else
		return false;
	return true;
}

void CProgress::ShowProgress()
{
	if (!OutFile && !Verbose) return;  // no output
	if (vTotalCount > 0)
	{
		// progress bar to be displayed
		char bar[PROGRESS_BAR_CHAR_NUM + 1];
		memset(bar, '.', PROGRESS_BAR_CHAR_NUM);
		bar[PROGRESS_BAR_CHAR_NUM] = 0;
		double p = (double)vCounter / vTotalCount;
		int n = (int)round(p * PROGRESS_BAR_CHAR_NUM);
		memset(bar, '=', n);
		if ((vCounter > 0) && (n < PROGRESS_BAR_CHAR_NUM)) bar[n] = '>';

		// ETC: estimated time to complete
		n = (int)_timer.size() - 20;  // ~20% as a sliding window size
		if (n < 0) n = 0;
		time_t now; time(&now);
		_timer.push_back(pair<double, time_t>(p, now));
		// in seconds
		double s = difftime(now, _timer[n].second);
		double diff = p - _timer[n].first;
		if (diff > 0)
			s = s / diff * (1 - p);
		else
			s = R_NaN;
		p *= 100;
		// if completed
		if (vCounter >= vTotalCount) s = difftime(now, _start_time);

		// output to a file / R connection
		if (OutFile)
		{
			ConnPutText(OutFile, "[%s] %2.0f%%, %s %s", bar, p,
				vCounter < vTotalCount ? "ETC:" : "used", time_str(s));
			int i, m;
			if (if_show_idx_cnt(i, m))
				ConnPutText(OutFile, " (%d/%d)", i, m);
			ConnPutText(OutFile, "\n");
			(*OutFile->fflush)(OutFile);
		}

		// output to stdout
		if (Verbose)
		{
			// check whether display based on the status files
			if (R_Process_Count && (*R_Process_Count > 1) &&
				R_Process_Index && (*R_Process_Index > 1) &&
				(vCounter < vTotalCount))
			{
				if ((int)R_Process_StatusFName.size() < *R_Process_Count) return;
				const int idx = (*R_Process_Index) - 1;
				for (int i=0; i < idx; i++)
					if (file_exists(R_Process_StatusFName[i])) return;
			}
			// display
			char buf[512];
			if (vCounter >= vTotalCount)
			{
				int n = snprintf(buf, sizeof(buf),
					"\r[%s] %2.0f%%, used %s", bar, p, time_str(s));
				int i, m;
				if (if_show_idx_cnt(i, m))
					snprintf(buf+n, sizeof(buf)-n, " (%d/%d)", i, m);
				if (R_Process_Count && *R_Process_Count>0)
					Rprintf("%s    ", buf);
				else
					Rprintf("%s    \n", buf);
			} else {
				double interval = difftime(now, _last_time);  // in seconds
				if ((vCounter <= 0) || (interval >= PROGRESS_INTERVAL_SECOND))
				{
					_last_time = now;
					int n = snprintf(buf, sizeof(buf),
						"\r[%s] %2.0f%%, ETC: %s", bar, p, time_str(s));
					int i, m;
					if (if_show_idx_cnt(i, m))
						n += snprintf(buf+n, sizeof(buf)-n, " (%d/%d)", i, m);
					Rprintf("%s    ", buf);
				}
			}
		}

	} else if (OutFile)
	{
		int n = vCounter / PROGRESS_LINE_NUM;
		n = (n / 100) + (n % 100 ? 1 : 0);
		string s(n, '.');
		const char *dt = datetime_str();
		if (vCounter > 0)
		{
			ConnPutText(OutFile, "[:%s (%dk lines)] %s", s.c_str(),
				vCounter/1000, dt);
		} else
			ConnPutText(OutFile, "[: (0 line)] %s", dt);
		int i, m;
		if (if_show_idx_cnt(i, m))
			ConnPutText(OutFile, " (%d/%d)", i, m);
		ConnPutText(OutFile, "\n");
		(*OutFile->fflush)(OutFile);
	}
}



// ===========================================================
// Pre-defined R objects
// ===========================================================

SEXP R_Geno_Dim2_Name = R_NilValue;
SEXP R_Geno_Dim3_Name = R_NilValue;
SEXP R_Dosage_Name    = R_NilValue;
SEXP R_Data_Name      = R_NilValue;
SEXP R_Data_Dim2_Name = R_NilValue;
SEXP R_Data_ListClass = R_NilValue;

int* R_Process_Index = NULL;  // the index of child process
int* R_Process_Count = NULL;  // the number of child processes
int* R_Process_Block_Index = NULL;  // the block index in the children process
int* R_Process_Block_Count = NULL;  // the # of blocks in children processes
vector<string> R_Process_StatusFName;  // list of file names for child processes
int R_Block_Index = 0;  // the index of block being used currently
int R_Block_Count = 0;  // the number of blocks, 0 when it is not used



// ===========================================================
// Define Functions
// ===========================================================

// the buffer of ArrayTRUEs
static vector<C_BOOL> TrueBuffer;

COREARRAY_DLL_LOCAL size_t RLength(SEXP val)
{
	return (!Rf_isNull(val)) ? XLENGTH(val) : 0;
}


COREARRAY_DLL_LOCAL SEXP RGetListElement(SEXP list, const char *name)
{
	SEXP elmt = R_NilValue;
	SEXP names = Rf_getAttrib(list, R_NamesSymbol);
	size_t n = RLength(names);
	for (size_t i = 0; i < n; i++)
	{
		if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
		{
			elmt = VECTOR_ELT(list, i);
			break;
		}
	}
	return elmt;
}


/// Allocate R object given by SVType
COREARRAY_DLL_LOCAL SEXP RObject_GDS(PdAbstractArray Node, size_t n,
	int &nProtected, bool bit1_is_logical)
{
	SEXP ans = R_NilValue;
	C_SVType SVType = GDS_Array_GetSVType(Node);

	if (COREARRAY_SV_INTEGER(SVType))
	{
		char classname[128];
		GDS_Node_GetClassName(Node, classname, sizeof(classname));
		if (strcmp(classname, "dBit1") == 0)
		{
			if (bit1_is_logical)
				PROTECT(ans = NEW_LOGICAL(n));
			else
				PROTECT(ans = NEW_INTEGER(n));
		} else if (GDS_R_Is_Logical(Node))
		{
			PROTECT(ans = NEW_LOGICAL(n));
		} else {
			PROTECT(ans = NEW_INTEGER(n));
			nProtected += GDS_R_Set_IfFactor(Node, ans);
		}
		nProtected ++;
	} else if (COREARRAY_SV_FLOAT(SVType))
	{
		PROTECT(ans = NEW_NUMERIC(n));
		nProtected ++;
	} else if (COREARRAY_SV_STRING(SVType))
	{
		PROTECT(ans = NEW_CHARACTER(n));
		nProtected ++;
	}

	return ans;
}


/// Append data to a GDS node
COREARRAY_DLL_LOCAL void RAppendGDS(PdAbstractArray Node, SEXP Val)
{
	switch (TYPEOF(Val))
	{
	case NILSXP:  // NULL
		break;
	case LGLSXP:  // logical
		GDS_Array_AppendData(Node, XLENGTH(Val), LOGICAL(Val), svInt32);
		break;
	case INTSXP:  // integer
		GDS_Array_AppendData(Node, XLENGTH(Val), INTEGER(Val), svInt32);
		break;
	case REALSXP:  // numeric
		GDS_Array_AppendData(Node, XLENGTH(Val), REAL(Val), svFloat64);
		break;
	case RAWSXP:  // RAW
		GDS_Array_AppendData(Node, XLENGTH(Val), RAW(Val), svInt8);
		break;
	case STRSXP:  // character
		{
			R_xlen_t n = XLENGTH(Val);
			vector<string> buf(n);
			for (R_xlen_t i=0; i < n; i++)
			{
				SEXP s = STRING_ELT(Val, i);
				if (s != NA_STRING) buf[i] = Rf_translateCharUTF8(s);
			}
			GDS_Array_AppendData(Node, n, &buf[0], svStrUTF8);
		}
		break;
	default:
		throw ErrSeqArray(
			"the user-defined function should return a vector, but receive a type (%d).",
			(int)TYPEOF(Val));
	}
}


COREARRAY_DLL_LOCAL C_BOOL *NeedArrayTRUEs(size_t len)
{
	if (len <= sizeof(ArrayTRUEs))
		return ArrayTRUEs;
	else if (len > TrueBuffer.size())
		TrueBuffer.resize(len, TRUE);
	return &TrueBuffer[0];
}


static char pretty_num_buffer[32];

/// Get pretty text for an integer with comma
COREARRAY_DLL_LOCAL const char *PrettyInt(int val)
{
	char *p = pretty_num_buffer + sizeof(pretty_num_buffer);
	*(--p) = 0;

	bool sign = (val < 0);
	if (sign) val = -val;

	int digit = 0;
	do {
		*(--p) = (val % 10) + '0';
		val /= 10;
		if (((++digit) >= 3) && (val > 0))
		{
			*(--p) = ',';
			digit = 0;
		}
	} while (val > 0);

	if (sign) *(--p) = '-';
	return p;
}


/// Text matching, return -1 when no maching
COREARRAY_DLL_LOCAL int MatchText(const char *txt, const char *list[])
{
	for (int i=0; *list; list++, i++)
	{
		if (strcmp(txt, *list) == 0)
			return i;
	}
	return -1;
}


/// Get the number of alleles
COREARRAY_DLL_LOCAL int GetNumOfAllele(const char *allele_list)
{
	if (*allele_list == 0) return 0;
	int n = 1;
	for (; *allele_list; allele_list++)
		if (*allele_list == ',') n++;
	return n;
}


/// Get the index in an allele list
COREARRAY_DLL_LOCAL int GetIndexOfAllele(const char *allele, const char *allele_list)
{
	const size_t len = strlen(allele);
	const char *st = allele_list;
	int idx = 0;
	while (*allele_list)
	{
		while ((*allele_list != ',') && (*allele_list != 0))
			allele_list ++;
		size_t n = allele_list - st;
		if ((len==n) && (strncmp(allele, st, n)==0))
			return idx;
		if (*allele_list == ',')
		{
			idx ++;
			allele_list ++;
			st = allele_list;
		}
	}
	return -1;
}


/// Get strings split by comma
COREARRAY_DLL_LOCAL void GetAlleles(const char *alleles, vector<string> &out)
{
	out.clear();
	const char *p, *s;
	p = s = alleles;
	do {
		if ((*p == 0) || (*p == ','))
		{
			out.push_back(string(s, p));
			if (*p == ',') p ++;
			s = p;
			if (*p == 0) break;
		}
		p ++;
	} while (1);
}


/// get PdGDSObj from a SEXP object
COREARRAY_DLL_LOCAL void GDS_PATH_PREFIX_CHECK(const char *path)
{
	for (; *path != 0; path++)
	{
		if ((*path == '~') || (*path == '@'))
		{
			throw SeqArray::ErrSeqArray(
				"the variable name contains an invalid prefix '%c'.",
				*path);
		}
	}
}


COREARRAY_DLL_LOCAL void GDS_VARIABLE_NAME_CHECK(const char *p)
{
	for (; *p != 0; p++)
	{
		if ((*p == '~') || (*p == '@') || (*p == '/'))
		{
			throw ErrSeqArray(
				"the variable name contains an invalid prefix '%c'.", *p);
		}
	}
}


/// get PdGDSObj from a SEXP object
COREARRAY_DLL_LOCAL string GDS_PATH_PREFIX(const string &path, char prefix)
{
	string s = path;
	for (int i=s.size()-1; i >= 0; i--)
	{
		if (s[i] == '/')
		{
			if (((int)s.size() > i+1) && (s[i+1] == '~'))
				s[i+1] = prefix;
			else
				s.insert(i+1, &prefix, 1);
			return s;
		}
	}

	if ((s.size() > 0) && (s[0] == '~'))
		s[0] = prefix;
	else
		s.insert(s.begin(), prefix);

	return s;
}


/// output to a connection
COREARRAY_DLL_LOCAL void ConnPutText(Rconnection file, const char *fmt, ...)
{
	va_list args;
	va_start(args, fmt);
	(*file->vfprintf)(file, fmt, args);
	va_end(args);
}

}
