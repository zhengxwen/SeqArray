// ===========================================================
//
// Index.h: Indexing Objects
//
// Copyright (C) 2016-2025    Xiuwen Zheng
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


#ifndef _HEADER_SEQ_INDEX_
#define _HEADER_SEQ_INDEX_

#include <string>
#include <vector>
#include <list>
#include <map>
#include <set>
#include <ctime>
#include <cctype>
#include <cstring>
#include <dTrait.h>
#include <R_GDS_CPP.h>
#include "vectorization.h"


extern "C"
{
#define class xclass
#define private xprivate
#include <R_ext/Connections.h>
#undef class
#undef private


// NO_R_v3_3 can be defined in Makevars
#ifdef NO_R_v3_3
COREARRAY_DLL_LOCAL Rconnection My_R_GetConnection(SEXP x);
#define R_GetConnection My_R_GetConnection
#endif


/// define missing value of RAW
#define NA_RAW     0xFF
}



namespace SeqArray
{

using namespace std;
using namespace CoreArray;


class ErrSeqArray;


// ===========================================================
// Run-length encoding (RLE) object
// ===========================================================

/// object with run-length encoding
template<typename TYPE> class COREARRAY_DLL_LOCAL C_RLE
{
public:
	friend class CChromIndex;

	/// constructor
	C_RLE()
	{
		TotalLength = 0;
		Position = AccIndex = AccOffset = 0;
	}

	void Init()
	{
		TotalLength = 0;
		vector<C_UInt32>::iterator p;
		for (p=Lengths.begin(); p != Lengths.end(); p++)
			TotalLength += *p;
		Position = AccIndex = AccOffset = 0;
	}

	void Add(TYPE &val, C_UInt32 len)
	{
		Values.push_back(val);
		Lengths.push_back(len);
	}

	void Clear()
	{
		Values.clear(); Lengths.clear();
		TotalLength = 0;
		Position = AccIndex = AccOffset = 0;
	}

	const TYPE &operator [](size_t pos)
	{
		if (pos >= TotalLength)
			throw "Invalid position in C_RLE.";
		if (pos < Position)
			Position = AccIndex = AccOffset = 0;
		for (; Position < pos; )
		{
			size_t L = Lengths[AccIndex];
			size_t n = L - AccOffset;
			if ((Position + n) <= pos)
			{
				AccIndex ++; AccOffset = 0;
			} else {
				n = pos - Position; AccOffset += n;
			}
			Position += n;
		}
		return Values[AccIndex];
	}

	inline bool Empty() const { return (TotalLength <= 0); }

protected:
	/// values according to Lengths, used in run-length encoding
	vector<TYPE> Values;
	/// lengths according to Values, used in run-length encoding
	vector<C_UInt32> Lengths;
	/// total number, = sum(Lengths)
	size_t TotalLength;
	/// the position relative to the total length
	size_t Position;
	/// the index in Lengths according to Position
	size_t AccIndex;
	/// the offset according the value of Lengths[AccIndex]
	size_t AccOffset;
};


// ===========================================================
// Indexing object
// ===========================================================

/// Indexing object with run-length encoding, or one bit per variant if all
///     values are 0 or 1 and it uses less memory
class COREARRAY_DLL_LOCAL CIndex
{
public:
	/// values according to Lengths, used in run-length encoding
	vector<int> Values;
	/// lengths according to Values, used in run-length encoding
	vector<C_UInt32> Lengths;

	/// constructor
	CIndex();

	/// load data and represent as run-length encoding, or one bit per variant
	///     if all values are 0 or 1 and it uses less memory; a dBit1 node is
	///     read with up to 'num_thread' threads
	void Init(PdContainer Obj, const char *varname, int num_thread=1);
	/// load data and represent as run-length encoding
	void InitOne(int num);
	/// return the accumulated sum of values and current value in Lengths and Values given by a position
	void GetInfo(size_t pos, C_Int64 &Sum, int &Value);
	/// get lengths with selection
	SEXP GetLen_Sel(const C_BOOL sel[]);
	/// get lengths and bool selection from a set of selected variants
	SEXP GetLen_Sel(const C_BOOL sel[], int &out_var_start, int &out_var_count,
		vector<C_BOOL> &out_var_sel);
	/// return true if empty
	inline bool Empty() const { return (TotalLength <= 0); }
	/// return true if there is an index stored in GDS
	inline bool HasIndex() const { return has_index; }
	/// return true if fixed length is one
	inline bool IsFixedOne() const { return Values.size()==1 && Values[0]==1; }
	/// the maximum value in Values
	inline int ValLenMax() const { return val_max; }
	/// the sum of all values, i.e., the total number of data points
	inline C_Int64 ValLenSum() const { return val_sum; }

protected:
	/// total number, = sum(Lengths)
	size_t TotalLength;
	/// the position relative to the total length
	size_t Position;
	/// the accumulated sum of values in Lengths and Values according to Position
	C_Int64 AccSum;
	/// the index in Lengths according to Position
	size_t AccIndex;
	/// the offset according the value of Lengths[AccIndex]
	size_t AccOffset;
	/// true if there is an index stored in GDS
	bool has_index;
	/// the maximum value in Values
	int val_max;
	/// the sum of all values
	C_Int64 val_sum;
	/// one bit per variant, the first variant is the lowest bit; if it is not
	///     empty, Values and Lengths are not used
	vector<C_UInt64> Bits;
	/// the number of ones in Bits before each block of 512 variants
	vector<C_UInt32> BitSum;

	/// read a dBit1 node to Bits with multiple threads, or return false without
	///     reading if there is only one thread
	bool ReadBits(PdContainer Obj, int num_thread);
	/// append the runs of the first 'n' variants in Bits to Values and Lengths
	void BitsToRLE(size_t n);
	/// return the value of a variant in Bits
	inline int BitValue(size_t pos) const
		{ return (Bits[pos >> 6] >> (pos & 63)) & 1; }
	/// return the number of ones in Bits before a variant
	C_Int64 BitRank(size_t pos) const;
};


/// Indexing object with run-length encoding for genotype indexing
class COREARRAY_DLL_LOCAL CGenoIndex
{
public:
	/// values according to Lengths, used in run-length encoding
	vector<C_UInt16> Values;
	/// lengths according to Values, used in run-length encoding
	vector<C_UInt32> Lengths;

	/// constructor
	CGenoIndex();

	/// load data and represent as run-length encoding
	void Init(PdContainer Obj, const char *varname);
	/// the current position in Lengths and Values
	struct TCursor
	{
		/// the position relative to the total length
		size_t Position;
		/// the accumulated sum of values in Lengths and Values according to Position
		C_Int64 AccSum;
		/// the index in Lengths according to Position
		size_t AccIndex;
		/// the offset according the value of Lengths[AccIndex]
		size_t AccOffset;
		/// constructor
		TCursor(): Position(0), AccSum(0), AccIndex(0), AccOffset(0) { }
	};

	/// return the accumulated sum of values and current value in Lengths and
	///     Values given by a position; 'cur' is moved to the position, and each
	///     thread should have its own one
	void GetInfo(size_t pos, C_Int64 &Sum, C_UInt8 &Value, TCursor &cur) const;
	/// the cursor used by the main thread
	inline TCursor &Cursor() { return _Cursor; }
	/// return true if empty
	inline bool Empty() const { return (TotalLength <= 0); }

protected:
	/// total number, = sum(Lengths)
	size_t TotalLength;
	/// the cursor used by the main thread
	TCursor _Cursor;
};



// ===========================================================
// Chromosome indexing
// ===========================================================

/// Chromosome indexing object
class COREARRAY_DLL_LOCAL CChromIndex
{
public:
	/// range object
	struct TRange
	{
		int Start;   ///< the starting position
		int Length;  ///< the length
	};

	typedef vector<TRange> TRangeList;

	/// map to TRangeList from chromosome coding
	map<string, TRangeList> Map;

	/// constructor
	CChromIndex();
	/// clear
	void Clear();
	/// represent chromosome codes as a RLE object in Map
	void AddChrom(PdGDSFolder Root);
	/// the total length of a TRangeList object
	size_t RangeTotalLength(const TRangeList &RngList);

	/// whether it is empty
	inline bool Empty() const { return Map.empty(); }
	/// return chromosome coding with the index 
	inline const string &operator [](size_t idx) { return RleChr[idx]; }
	/// return the RLE representation of chromosome: value
	inline vector<string> &RLE_Values() { return RleChr.Values; }
	/// return the RLE representation of chromosome: length
	inline vector<C_UInt32> &RLE_Lengths() { return RleChr.Lengths; }

protected:
	/// indexing chromosome
	C_RLE<string> RleChr;
};



// ===========================================================
// Genomic Range Sets
// ===========================================================

/// Genomic Range Set Object
class COREARRAY_DLL_LOCAL CRangeSet
{
public:
	/// range object
	struct TRange
	{
		int Start;     ///< the starting position
		int End;       ///< the ending (always, End >= Start)
	};

	void Clear();
	void AddRange(int start, int end);
	bool IsIncluded(int point);
	void GetRanges(int Start[], int End[]);
	inline size_t Size() const { return _RangeSet.size(); }

protected:
	/// strict weak ordering for non-overlapping, == when overlapping
	struct less_range
	{
    	bool operator()(const TRange &lhs, const TRange &rhs) const;
	};

	/// 
	set<TRange, less_range> _RangeSet;
};




// ===========================================================
// SeqArray GDS file information
// ===========================================================

class CFileInfo;

/// selection object used in GDS file
struct COREARRAY_DLL_LOCAL TSelection
{
	friend class CFileInfo;

	struct COREARRAY_DLL_LOCAL TSampStruct {
		ssize_t length;
		ssize_t offset;
		C_BOOL *sel;
	};

	TSelection *Link;  ///< the pointer to the last one

	ssize_t varTrueNum;  ///< the number of TRUEs in pVariant, -1 for requiring initialization
	ssize_t varStart;    ///< the start position of the first TRUE in pVariant
	ssize_t varEnd;      ///< the next position of the last TRUE in pVariant

	/// constructor, all samples and variants are selected
	TSelection(CFileInfo &File);
	/// destructor
	~TSelection();

	/// return the sample selection, allocated with all TRUEs if it is NULL
	C_BOOL *pSample();
	/// return the variant selection, allocated with all TRUEs if it is NULL
	C_BOOL *pVariant();
	/// select all samples, and the sample selection is not allocated if NULL
	void SelectAllSample();
	/// select all variants, and the variant selection is not allocated if NULL
	void SelectAllVariant();

	/// get the pointer to the sample reading structure
	TSampStruct *GetStructSample();
	/// clear the structure of selected samples for resetting the sample filter
	void ClearStructSample();

	/// get the structure of selected variants
	void GetStructVariant();
	/// clear selected varaints
	void ClearSelectVariant();
	/// clear the structure of selected variants for resetting the variant filter
	void ClearStructVariant();

	/// pack pSample and pVariant into bit vectors to save memory when the
	///     selection is pushed to the stack (pSample and pVariant are
	///     (C_BOOL*)1 after packing unless NULL, and the selection should not
	///     be used until unpacked)
	void Pack();
	/// unpack the bit vectors to pSample and pVariant, when the selection is
	///     popped from the stack
	void Unpack();
	/// return the index of the first selected variant in [start, numVar) of
	///     a packed selection, or numVar if there is no selected variant
	size_t NextSelVariant(size_t start) const;

private:
	C_BOOL *_pSample;   ///< sample selection, NULL for all samples, (C_BOOL*)1 if packed in bitSample
	C_BOOL *_pVariant;  ///< variant selection, NULL for all variants, (C_BOOL*)1 if packed in bitVariant
	size_t numSamp;    ///< the total number of samples
	size_t numVar;     ///< the total number of variants
	size_t numPloidy;  ///< the ploidy
	C_BOOL *pFlagGenoSel;  ///< the pointer to the genotype selection according to the selected samples
	vector<TSampStruct> pSampList;
	vector<C_UInt8> bitSample;   ///< packed sample selection, (numSamp+7)/8 bytes
	vector<C_UInt8> bitVariant;  ///< packed variant selection, (numVar+7)/8 bytes
};


/// GDS variable structure used in SeqArray::seqGetData()
struct COREARRAY_DLL_LOCAL TVarMap
{
public:
	/// function call according to a GDS node
	typedef SEXP (*TFunction)(CFileInfo &File, TVarMap &Var, void *param);

	string Name;     ///< the variable name
	PdGDSObj Obj;    ///< GDS node
	int ObjID;       ///< GDS node ID stored in gdsfmt
	int NDim;        ///< the number of dimensions
	C_Int32 Dim[4];  ///< the size of each dimension
	TFunction Func;  ///< function pointer to get an R object
	bool IsBit1;     ///< ture if it is dBit1
	CIndex Index;    ///< indexing

	TVarMap();       ///< constructor
	/// initialize assuming no indexing
	void Init(CFileInfo &file, const string &varnm, TFunction fc);
	/// initialize with possible indexing, which is read with up to 'num_thread'
	///     threads
	void InitWtIndex(CFileInfo &file, const string &varnm, TFunction fc,
		int num_thread=1);

private:
	void get_obj(CFileInfo &file, const string &varnm);
};


/// A GDS node for reading with multiple threads, using GDS_ParNode_*() in the
///     gdsfmt package: the main thread uses the node, and each of the other
///     threads has its own handle of the same file
class COREARRAY_DLL_LOCAL CThreadNodes
{
public:
	/// the function called by the i-th thread with its own GDS node, it should
	///     not call any R function which allocates memory or gives an error
	typedef void (*TProc)(PdAbstractArray node, int i, void *param);

	/// constructor, called by the main thread; one thread is used if the file
	///     can not be opened again; if 'by_block' is true, not more threads than
	///     the compressed blocks, for a function called for each chromosome
	///     which takes less time on processing the data than on reading, since
	///     each time a thread decompresses a block from the beginning
	CThreadNodes(PdAbstractArray node, int num_thread, bool by_block=false)
	{
		_Obj = GDS_ParNode_Init(node, num_thread);
		const int n = GDS_ParNode_NumBlock(_Obj);
		if (by_block && (n < NumThread()))
		{
			GDS_ParNode_Free(_Obj);
			_Obj = GDS_ParNode_Init(node, n);
		}
	}
	/// destructor, close the additional file handles
	~CThreadNodes() { GDS_ParNode_Free(_Obj); }
	/// the number of threads including the main thread
	inline int NumThread() const { return GDS_ParNode_NumThread(_Obj); }
	/// call proc(node, i, param) for i = 0, .., NumThread()-1, and wait for
	///     all of the threads; the first error is thrown after they finish
	inline void Run(TProc proc, void *param)
		{ GDS_ParNode_Run(_Obj, proc, param); }
	/// the same as GDS_Array_ReadDataEx() using all of the threads
	inline void Read(const C_Int32 *start, const C_Int32 *length,
		const C_BOOL *const sel[], void *out, enum C_SVType sv)
		{ GDS_ParNode_ReadDataEx(_Obj, start, length, sel, out, sv); }

private:
	PdParNode _Obj;  ///< the GDS node of each thread
	// not copyable
	CThreadNodes(const CThreadNodes &);
	CThreadNodes &operator= (const CThreadNodes &);
};


/// The positions of consecutive variants cached in a sliding window, instead
///     of loading the positions of all variants into memory; it is efficient
///     when the variant index increases, since the GDS node is read forward
class COREARRAY_DLL_LOCAL CPositionCache
{
public:
	/// constructor
	CPositionCache();
	/// reset with the GDS node 'position', and clear the cached positions
	void Reset(PdAbstractArray node, C_Int32 num_variant);
	/// the GDS node 'position'
	inline PdAbstractArray Node() const { return _Node; }
	/// return the position of the variant with index 'idx' (starting from 0)
	inline C_Int32 operator[](C_Int32 idx)
	{
		if ((idx < _Start) || (idx >= _End)) Load(idx, idx+1);
		return _Buffer[idx - _Start];
	}
	/// read the positions of selected variants in [start, start+len) to 'out'
	void Read(C_Int32 start, C_Int32 len, const C_BOOL *sel, C_Int32 *out);
	/// set flag[i]=TRUE for the variants in [start, end) (e.g., a run of the
	///     same chromosome) with positions in 'rng', only if sel[i]=TRUE when
	///     'sel' is not NULL; the minimum and maximum positions of each piece
	///     of [start, end) in a chunk of variants are kept, so a piece is
	///     skipped without reading if no position in it can be in 'rng';
	///     in a piece with positions in ascending order, the variants in
	///     each range are found by binary search
	void FindInRange(C_Int32 start, C_Int32 end, CRangeSet &rng,
		const C_BOOL *sel, C_BOOL *flag);
	/// the same as calling FindInRange() for each of the runs in 'run' with up
	///     to 'num_thread' threads
	void FindInRangeThread(const CChromIndex::TRangeList &run, CRangeSet &rng,
		const C_BOOL *sel, C_BOOL *flag, int num_thread);
	/// append the variants in [start, end) with a position in 'q' (nq positions
	///     in ascending order, duplicates are allowed) to 'idx' (starting from
	///     1) and 'pos', only if sel[i]=TRUE when 'sel' is not NULL; a piece of
	///     [start, end) is skipped in the same way as in FindInRange()
	void FindMatch(C_Int32 start, C_Int32 end, const int q[], size_t nq,
		const C_BOOL *sel, vector<int> &idx, vector<int> &pos);
	/// the same as calling FindMatch() for each of the runs in 'rng' with up to
	///     'num_thread' threads; the output of the i-th thread is appended to
	///     idx[i] and pos[i], in the order of variants
	void FindMatchThread(const CChromIndex::TRangeList &rng, const int q[],
		size_t nq, const C_BOOL *sel, int num_thread,
		vector< vector<int> > &idx, vector< vector<int> > &pos);
	/// the number of variants in a chunk
	static const C_Int32 CHUNK_SIZE;

private:
	/// the minimum and maximum positions of variants in [start, End), and
	///     whether the positions are in ascending order
	struct TMinMax { C_Int32 End, Min, Max; bool Sorted; };
	/// the variants in [Start, End) to be read by a thread
	struct TPiece { C_Int32 Start, End; TMinMax MM; };
	/// the parameters and output of the threads in FindMatchThread()
	struct TMatchParam;
	/// the parameters of the threads in FindInRangeThread()
	struct TRangeParam;

	PdAbstractArray _Node;    ///< the GDS node 'position'
	C_Int32 _NumVariant;      ///< the total number of variants
	C_Int32 _Start;           ///< the variant index of _Buffer[0]
	C_Int32 _End;             ///< the cached variants are in [_Start, _End)
	vector<C_Int32> _Buffer;  ///< the cached positions
	map<C_Int32, TMinMax> _MinMax;  ///< start ==> minimum and maximum positions
	/// cache the positions of variants in [st, ed)
	void Load(C_Int32 st, C_Int32 ed);
	/// return the positions of variants in [st, ed), valid until next loading
	const C_Int32 *Positions(C_Int32 st, C_Int32 ed);
	/// return the minimum and maximum positions of variants in [st, ed)
	const TMinMax &MinMax(C_Int32 st, C_Int32 ed);
	/// get the minimum and maximum of p[0], .., p[ed-st-1]
	static void GetMinMax(const C_Int32 *p, C_Int32 st, C_Int32 ed, TMinMax &v);
	/// FindMatch() for the positions 'p' of the variants in [st, ed)
	static void MatchPiece(const C_Int32 *p, C_Int32 st, C_Int32 ed,
		const TMinMax &mm, const int *q, const int *qe, const C_BOOL *sel,
		vector<int> &idx, vector<int> &pos);
	/// the function called by each thread in FindMatchThread()
	static void MatchThread(PdAbstractArray node, int i, void *param);
	/// whether any range [rs[k], re[k]] overlaps [mm.Min, mm.Max], and set the
	///     first one to 'k'
	static bool RangeOverlap(const vector<int> &rs, const vector<int> &re,
		const TMinMax &mm, size_t &k);
	/// FindInRange() for the positions 'p' of the variants in [st, ed), and
	///     'k' is the first range which could be used
	static void RangePiece(const C_Int32 *p, C_Int32 st, C_Int32 ed,
		const TMinMax &mm, const vector<int> &rs, const vector<int> &re,
		size_t k, CRangeSet &rng, const C_BOOL *sel, C_BOOL *flag);
	/// the function called by each thread in FindInRangeThread()
	static void RangeThread(PdAbstractArray node, int i, void *param);
	/// divide the runs into the pieces with any selected variant; MM.End=0 if
	///     the minimum and maximum positions are unknown
	void GetPieces(const CChromIndex::TRangeList &run, const C_BOOL *sel,
		vector<TPiece> &pieces) const;
	/// keep the minimum and maximum positions found by the threads
	void SetMinMax(const vector<TPiece> &pieces);
};


/// GDS file object
class COREARRAY_DLL_LOCAL CFileInfo
{
public:
	friend struct TVarMap;

	/// constructor
	CFileInfo(PdGDSFolder root=NULL);
	/// destructor
	~CFileInfo();

	/// reset the root of GDS file
	void ResetRoot(PdGDSFolder root);

	/// get the current selection
	TSelection &Selection();
	/// push a new selection to the list of selection
	TSelection &Push_Selection(bool init_samp, bool init_var);
	/// pop back a selection
	void Pop_Selection();

	/// return _Chrom which has been initialized
	CChromIndex &Chromosome();
	/// reload chromosome coding when it is changed
	void ResetChromosome();
	/// return the GDS node 'position' after checking its dimension
	PdAbstractArray PositionObj();
	/// return the positions cached in a sliding window
	CPositionCache &PositionCache();
	/// clear the cached positions when 'position' is changed
	void ResetPosition();

	/// return _GenoIndex which has been initialized
	CGenoIndex &GenoIndex();

	/// return variable structure with possible indexing
	map<string, TVarMap> &VarMap() { return _VarMap; }

	/// get gds object
	PdAbstractArray GetObj(const char *name, C_BOOL MustExist);

	/// the gds file
	inline PdGDSFile File() { return _File; }
	/// the root of gds file
	inline PdGDSFolder Root() { return _Root; }
	/// the total number of samples
	inline int SampleNum() const { return _SampleNum; }
	/// the total number of variants
	inline int VariantNum() const { return _VariantNum; }
	/// ploidy
	inline int Ploidy() const { return _Ploidy; }

	/// get the number of selected samples
	int SampleSelNum();
	/// get the number of selected variants
	int VariantSelNum();

protected:
	PdGDSFile _File;       ///< the GDS file
	PdGDSFolder _Root;     ///< the root of GDS file
	TSelection *_SelList;  ///< the pointer to the sample and variant selections
	int _SampleNum;   ///< the total number of samples
	int _VariantNum;  ///< the total number of variants
	int _Ploidy;      ///< ploidy

	CChromIndex _Chrom;  ///< chromosome indexing
	CPositionCache _PosCache;   ///< positions cached in a sliding window
	CGenoIndex _GenoIndex;  ///< the indexing object for genotypes
	map<string, TVarMap> _VarMap;  ///< the indexing objects for seqGetData()

private:
	inline void clear_selection();
};

/// GDS files with specified IDs
extern std::map<int, CFileInfo> COREARRAY_DLL_LOCAL GDSFile_ID_Info;

/// get the associated CFileInfo
COREARRAY_DLL_LOCAL CFileInfo &GetFileInfo(SEXP gdsfile);

/// get TVarMap from a variable name
COREARRAY_DLL_LOCAL TVarMap &VarGetStruct(CFileInfo &File, const string &name,
	int num_thread=1);


/// Vector read from a GDS node
template<typename TYPE> class COREARRAY_DLL_LOCAL CVectorRead
{
public:
	/// constructor
	CVectorRead(PdContainer obj, C_BOOL *selbase, C_Int32 st, C_Int32 nTRUE)
	{
		Obj = obj; SelBase = selbase;
		Start = st; NumTRUE = nTRUE;
	}
	/// read
	template<typename OUTTYPE> int Read(OUTTYPE out[], int nmax)
	{
		if (nmax > NumTRUE) nmax = NumTRUE;
		if (nmax > 0)
		{
			C_BOOL *ss = SelBase + Start, *p = ss;
			for (int m=nmax; m > 0;) if (*p++) m--;
			C_Int32 Len = p - ss;
			GDS_Array_ReadDataEx(Obj, &Start, &Len, &ss, out, TdTraits<OUTTYPE>::SVType);
			Start += Len;
			NumTRUE -= nmax;
		}
		return nmax;
	}

private:
	PdContainer Obj;    ///< a GDS node
	C_BOOL *SelBase;    ///< the pointer to the start of selection
	C_Int32 Start;      ///< the start position of selection
	C_Int32 NumTRUE;    ///< the total number of selected variants after Start
};



// ===========================================================
// GDS Variable Type
// ===========================================================

class COREARRAY_DLL_LOCAL CVariable
{
public:
	enum TVarType
	{
		ctNone,
		ctBasic,       ///< sample.id, variant.id, etc
		ctGenotype,    ///< genotypes or alleles
		ctDosage,      ///< dosage of reference or specified allele
		ctPhase,       ///< phase information
		ctInfo,        ///< variant annotation info field
		ctFormat,      ///< variant annotation format field
		ctSampleAnnot  ///< sample annotation
	};
};


/// The abstract class for applying functions marginally
class COREARRAY_DLL_LOCAL CVarApply: public CVariable
{
protected:
	TVarType fVarType;       ///< VCF data type
	ssize_t MarginalStart;   ///< the start position in MarginalSelect
	ssize_t MarginalEnd;     ///< the ending position in MarginalSelect
	C_BOOL *MarginalSelect;  ///< pointer to variant selection

public:
	PdAbstractArray Node;  ///< the GDS variable
	C_Int32 Position;  ///< the index of variant/sample, starting from ZERO

	/// constructor
	CVarApply();
	/// destructor
	virtual ~CVarApply();

	/// reset
	virtual void Reset();
	/// move to the next element
	virtual bool Next();

	/// return an R object for the next call 'ReadData()'
	virtual SEXP NeedRData(int &nProtected) = 0;
	/// read data to R object
	virtual void ReadData(SEXP val) = 0;

	/// variable type
	inline TVarType VarType() const { return fVarType; }

	/// need a pointer to size of TRUEs
	C_BOOL *NeedTRUEs(size_t size);

private:
	vector<C_BOOL> _TRUE;
};


/// The abstract class for applying functions by variant
class COREARRAY_DLL_LOCAL CApply_Variant: public CVarApply
{
public:
	/// constructor
	CApply_Variant();
	/// constructor with file information
	CApply_Variant(CFileInfo &File);

protected:
	void InitMarginal(CFileInfo &File);
};


class COREARRAY_DLL_LOCAL CVarApplyList: public vector<CVarApply*>
{
public:
	~CVarApplyList();

	/// return false if any return false, otherwise return true
	bool CallNext();
};



// ===========================================================
// Progress object
// ===========================================================

class COREARRAY_DLL_LOCAL CProgress
{
public:
	CProgress(C_Int64 count, SEXP Rconn, bool verbose);
	~CProgress();

	void Forward(C_Int64 Inc=1);
	void ShowProgress();

	inline C_Int64 Counter() const { return vCounter; }
	inline C_Int64 TotalCount() const { return vTotalCount; }

protected:
	C_Int64 vTotalCount;  ///< the total number
	C_Int64 vCounter;     ///< the current counter
	Rconnection OutFile;  ///< R connection output
	bool Verbose;         ///< whether display on stdout via Rprintf()
	C_Int64 FwdCnt;       ///< the number of calling Forward()
	time_t _start_time;   ///< the starting time
	time_t _last_time;    ///< last saved time for calculating the interval
	double _start, _step;
	C_Int64 _hit;
	vector< pair<double, time_t> > _timer;
};



// ===========================================================
// Pre-defined R objects
// ===========================================================

extern SEXP R_Geno_Dim2_Name;
extern SEXP R_Geno_Dim3_Name;
extern SEXP R_Dosage_Name;
extern SEXP R_Data_Name;
extern SEXP R_Data_Dim2_Name;
extern SEXP R_Data_ListClass;

// the index of child process
extern int* R_Process_Index;
// the number of child processes
extern int* R_Process_Count;
// the block index in the children process
extern int* R_Process_Block_Index;
// the total number of blocks in children processes
extern int* R_Process_Block_Count;
// list of file names for child processes
extern vector<string> R_Process_StatusFName;
// the index of block being used currently
extern int R_Block_Index;
// the number of blocks, 0 when it is not used
extern int R_Block_Count;


// ===========================================================
// Define Functions
// ===========================================================

/// Get the number of TRUEs
#define GetNumOfTRUE(ptr, n)    vec_i8_cnt_nonzero((C_Int8*)(ptr), n)


/// return the length in val, it is safe to call when val=R_NilValue
COREARRAY_DLL_LOCAL size_t RLength(SEXP val);

/// get the list element named str, or return R_NilValue
COREARRAY_DLL_LOCAL SEXP RGetListElement(SEXP list, const char *name);

/// allocate R object given by SVType
COREARRAY_DLL_LOCAL SEXP RObject_GDS(PdAbstractArray Node, size_t n,
	int &nProtected, bool bit1_is_logical);

/// append data to a GDS node
COREARRAY_DLL_LOCAL void RAppendGDS(PdAbstractArray Node, SEXP Val);


/// requires a vector of TRUEs
COREARRAY_DLL_LOCAL C_BOOL *NeedArrayTRUEs(size_t len);

/// Get pretty text for an integer with comma
COREARRAY_DLL_LOCAL const char *PrettyInt(int val);

/// Text matching, return -1 when no maching
COREARRAY_DLL_LOCAL int MatchText(const char *txt, const char *list[]);

/// Get the number of alleles
COREARRAY_DLL_LOCAL int GetNumOfAllele(const char *allele_list);

/// Get the index in an allele list
COREARRAY_DLL_LOCAL int GetIndexOfAllele(const char *allele, const char *allele_list);

/// Get strings split by comma
COREARRAY_DLL_LOCAL void GetAlleles(const char *alleles, vector<string> &out);


/// get PdGDSObj from a SEXP object
COREARRAY_DLL_LOCAL void GDS_PATH_PREFIX_CHECK(const char *path);

/// check variable name
COREARRAY_DLL_LOCAL void GDS_VARIABLE_NAME_CHECK(const char *p);

/// get PdGDSObj from a SEXP object
COREARRAY_DLL_LOCAL string GDS_PATH_PREFIX(const string &path, char prefix);


/// output to a connection
COREARRAY_DLL_LOCAL void ConnPutText(Rconnection file, const char *fmt, ...);

/// time interval to string
COREARRAY_DLL_LOCAL const char *time_str(double s);



// ===========================================================
// Define Exception
// ===========================================================

/// the error messages for an invalid index, e.g., annotation/info/@AA
extern COREARRAY_DLL_LOCAL const char *ERR_INDEX_VALUE;  ///< index name
extern COREARRAY_DLL_LOCAL const char *ERR_INDEX_SUM;    ///< index and data

class ErrSeqArray: public ErrCoreArray
{
public:
	ErrSeqArray(): ErrCoreArray()
		{ }
	ErrSeqArray(const char *fmt, ...): ErrCoreArray()
		{ _COREARRAY_ERRMACRO_(fmt); }
	ErrSeqArray(const std::string &msg): ErrCoreArray()
		{ fMessage = msg; }
};

}

#endif /* _HEADER_SEQ_INDEX_ */
