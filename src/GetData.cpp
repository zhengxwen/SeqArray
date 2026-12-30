// ===========================================================
//
// GetData.cpp: Get data from a SeqArray GDS file
//
// Copyright (C) 2015-2025    Xiuwen Zheng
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

#include "Index.h"
#include "ReadByVariant.h"
#include "ReadBySample.h"
#include <deque>


namespace SeqArray
{

// the mode of R data allowing sparse matrix, defined in >= gdsfmt_1.23.6
#ifndef GDS_R_READ_ALLOW_SP_MATRIX
#   define GDS_R_READ_ALLOW_SP_MATRIX    0
#endif

// check macro
#define CHECK_SAMPLE_DIMENSION    \
	if ((vm.NDim != 1) || (vm.Dim[0] != File.SampleNum()))    \
		throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
#define CHECK_VARIANT_ONE_DIMENSION    \
	if ((vm.NDim != 1) || (vm.Dim[0] != File.VariantNum()))    \
		throw ErrSeqArray(ERR_DIM, vm.Name.c_str());


// error information
static const char *ERR_DIM = "Invalid dimension of '%s'.";

// variable list
static const string VAR_SAMP_ID("sample.id");
static const string VAR_POSITION("position");
static const string VAR_CHROM("chromosome");
static const string VAR_ID("variant.id");
static const string VAR_ALLELE("allele");
static const string VAR_ANNOT_ID("annotation/id");
static const string VAR_ANNOT_QUAL("annotation/qual");
static const string VAR_ANNOT_FILTER("annotation/filter");
static const string VAR_GENOTYPE("genotype");
static const string VAR_GENO_INDEX("@genotype");
static const string VAR_PHASE("phase");

// variable list: internally generated
static const string VAR_CHROM_RLE("$chromosome");
static const string VAR_DOSAGE("$dosage");
static const string VAR_DOSAGE_ALT("$dosage_alt");
static const string VAR_DOSAGE_ALT2("$dosage_alt2");
static const string VAR_DOSAGE_SP("$dosage_sp");
static const string VAR_DOSAGE_SP2("$dosage_sp2");
static const string VAR_NUM_ALLELE("$num_allele");
static const string VAR_REF_ALLELE("$ref");
static const string VAR_ALT_ALLELE("$alt");
static const string VAR_CHROM_POS("$chrom_pos");
static const string VAR_CHROM_POS2("$chrom_pos2");
static const string VAR_CHROM_POS_ALLELE("$chrom_pos_allele");
static const string VAR_SAMPLE_INDEX("$sample_index");
static const string VAR_VARIANT_INDEX("$variant_index");


/// the parameter structure in TVarMap::TFunction
struct COREARRAY_DLL_LOCAL TParam
{
	int use_raw;
	int padNA;
	int tolist;
	SEXP Env;
	int nthread;  ///< the number of threads
	/// constructor
	TParam(int _useraw, int _padNA, int _tolist, SEXP _Env, int _nthread)
	{
		use_raw = _useraw;
		padNA = _padNA;
		tolist = _tolist;
		Env = _Env;
		nthread = _nthread;
	}
};


// ===========================================================
// Get data from a working space
// ===========================================================

/// the same as GDS_R_Array_Read(), but read the node with up to 'nthread'
///     threads; one thread is used if a sparse matrix is returned
///     (return an unprotected R object)
static SEXP array_read(PdAbstractArray Obj, const C_Int32 *Start,
	const C_Int32 *Length, const C_BOOL *const Sel[], C_UInt32 UseMode,
	int nthread)
{
	const int MAX_NDIM = 4;  // see TVarMap
	const int ndim = GDS_Array_DimCnt(Obj);
	if (ndim > MAX_NDIM) nthread = 1;
	if ((nthread > 1) && (UseMode & GDS_R_READ_ALLOW_SP_MATRIX) && (ndim <= 2))
	{
		char classname[32] = { 0 };
		GDS_Node_GetClassName(Obj, classname, sizeof(classname));
		// dSparse* (old format) or dSp* (new format, gdsfmt >= v1.50.4)
		if (strncmp(classname, "dSp", 3) == 0) nthread = 1;
	}

	// the number of selected values
	C_Int32 St[MAX_NDIM] = { 0 }, Len[MAX_NDIM], Cnt[MAX_NDIM];
	R_xlen_t n = 1;
	if (nthread > 1)
	{
		if (Start) memcpy(St, Start, sizeof(C_Int32)*ndim);
		if (Length)
			memcpy(Len, Length, sizeof(C_Int32)*ndim);
		else
			GDS_Array_GetDim(Obj, Len, MAX_NDIM);
		for (int i=0; i < ndim; i++)
		{
			Cnt[i] = vec_i8_cnt_nonzero((const int8_t*)Sel[i], Len[i]);
			n *= Cnt[i];
		}
		// at least one for each thread
		if (nthread > Cnt[0]) nthread = Cnt[0];
	}
	if ((nthread <= 1) || (n <= 0))
		return GDS_R_Array_Read(Obj, Start, Length, Sel, UseMode);

	// An R error does not call the destructor of CThreadNodes, which closes
	//     the additional files, so no R function is called with 'nodes'
	SEXP rv_ans;
	const enum C_SVType sv = GDS_Array_GetSVType(Obj);
	if (COREARRAY_SV_STRING(sv))
	{
		vector<string> buf;
		{
			CThreadNodes nodes(Obj, nthread);
			if (nodes.NumThread() > 1)
			{
				buf.resize(n);
				nodes.Read(St, Len, Sel, &buf[0], svStrUTF8);
			}
		}
		if (buf.empty())  // only one thread
			return GDS_R_Array_Read(Obj, Start, Length, Sel, UseMode);
		rv_ans = PROTECT(NEW_CHARACTER(n));
		for (R_xlen_t i=0; i < n; i++)
		{
			string &s = buf[i];
			SET_STRING_ELT(rv_ans, i,
				Rf_mkCharLenCE(s.c_str(), s.size(), CE_UTF8));
			string().swap(s);  // release the memory
		}
	} else {
		void *p;
		enum C_SVType out_sv = svInt32;
		bool is_factor = false;
		if (COREARRAY_SV_INTEGER(sv))
		{
			const int ext = GDS_R_Is_ExtType(Obj);  // 1: logical, 2: factor
			if (ext == 1)
			{
				rv_ans = PROTECT(NEW_LOGICAL(n));
				p = LOGICAL(rv_ans);
			} else if ((UseMode & GDS_R_READ_ALLOW_RAW_TYPE) && (ext == 0) &&
				(GDS_Array_GetBitOf(Obj) <= 8))
			{
				rv_ans = PROTECT(NEW_RAW(n));
				p = RAW(rv_ans); out_sv = svUInt8;
			} else {
				rv_ans = PROTECT(NEW_INTEGER(n));
				p = INTEGER(rv_ans);
				is_factor = (ext == 2);
			}
		} else if (COREARRAY_SV_FLOAT(sv))
		{
			rv_ans = PROTECT(NEW_NUMERIC(n));
			p = REAL(rv_ans); out_sv = svFloat64;
		} else {
			return GDS_R_Array_Read(Obj, Start, Length, Sel, UseMode);
		}
		{
			CThreadNodes nodes(Obj, nthread);
			nodes.Read(St, Len, Sel, p, out_sv);
		}
		if (is_factor) UNPROTECT(GDS_R_Set_IfFactor(Obj, rv_ans));
	}

	// dimension
	if (ndim > 1)
	{
		SEXP dim = PROTECT(NEW_INTEGER(ndim));
		for (int i=0; i < ndim; i++) INTEGER(dim)[i] = Cnt[ndim-1-i];
		SET_DIM(rv_ans, dim);
		UNPROTECT(1);
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get sample id from 'sample.id'
static SEXP get_sample_1d(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	C_BOOL *ss = File.Selection().pSample();
	return GDS_R_Array_Read(Var.Obj, NULL, NULL, &ss,
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0));
}

/// read the positions of selected variants with up to 'nthread' threads
///     (return an unprotected R object)
static SEXP read_position(CFileInfo &File, int nthread)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = NEW_INTEGER(n);
	if (nthread > n) nthread = n;
	if (nthread > 1)
	{
		TSelection &Sel = File.Selection();
		const C_BOOL *ss = Sel.pVariant() + Sel.varStart;
		C_Int32 st = Sel.varStart, len = Sel.varEnd - Sel.varStart;
		int *p = INTEGER(rv_ans);
		// no R function is called with 'nodes', see array_read()
		CThreadNodes nodes(File.PositionCache().Node(), nthread);
		if (nodes.NumThread() > 1)
		{
			nodes.Read(&st, &len, &ss, p, svInt32);
			return rv_ans;
		}
	}
	if (n > 0)
	{
		// read via the positions cached in a sliding window, instead of
		//     loading the positions of all variants into memory
		TSelection &Sel = File.Selection();
		File.PositionCache().Read(Sel.varStart, Sel.varEnd - Sel.varStart,
			Sel.pVariant() + Sel.varStart, INTEGER(rv_ans));
	}
	return rv_ans;
}

/// get position from 'position'
static SEXP get_position(CFileInfo &File, TVarMap &Var, void *param)
{
	return read_position(File, ((const TParam*)param)->nthread);
}

/// get chromosome from 'chromosome'
static SEXP get_chrom(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		SEXP lastR = Rf_mkChar("");
		string lastS;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const string &ss = Chrom[i];
				if (ss != lastS)
				{
					lastS = ss;
					lastR = Rf_mkChar(ss.c_str());
				}
				SET_STRING_ELT(rv_ans, p++, lastR);
				n--;
			}
		}
	}
	UNPROTECT(1);
	return rv_ans;
}


// Using the S4Vectors package for RLE-coded chromosome

extern "C"
{
	SEXP LANG_NEW_RLE = NULL;
}

/// create a S4Vectors::Rle object
inline static SEXP new_s4vectors_rle(const vector<string> &val,
	const vector<int> &len)
{
	// LANG_NEW_RLE = quote(new("Rle", values=values, lengths=lengths))
	SEXP epr = PROTECT(LANG_NEW_RLE);
	const int n = val.size();
	// parameter: values
	SEXP var_val = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		for (int i=0; i < n; i++)
		{
			const string &s = val[i];
			SET_STRING_ELT(var_val, i, Rf_mkCharLen(s.c_str(), s.size()));
		}
	}
	// parameter: lengths
	SEXP var_len = PROTECT(NEW_INTEGER(n));
	if (n > 0)
		memcpy(INTEGER(var_len), &len[0], sizeof(int)*n);
	// set parameters
	SETCADDR(epr, var_val);   // parameter: values
	SETCADDDR(epr, var_len);  // parameter: lengths
	// call
	SEXP rv = PROTECT(Rf_eval(epr, R_GlobalEnv));
	// free
	SETCADDR(epr, R_NilValue);   // parameter: values
	SETCADDDR(epr, R_NilValue);  // parameter: lengths
	UNPROTECT(4);
	// output
	return rv;
}

/// get RLE-coded chromosome from '$chromosome'
static SEXP get_chrom_rle(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	vector<int> rle_len;
	vector<string> rle_val;
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t i = Sel.varStart;
		string lastS;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const string &ss = Chrom[i];
				if ((ss != lastS) || rle_len.empty())
				{
					rle_len.push_back(1);
					rle_val.push_back(ss);
					lastS = ss;
				} else {
					rle_len.back()++;
				}
				n--;
			}
		}
	}
	// return S4Vectors::Rle
	return new_s4vectors_rle(rle_val, rle_len);
}

/// get variant-specific data from node without indexing (e.g., variant.id)
static SEXP get_data_1d(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	TSelection &Sel = File.Selection();
	Sel.GetStructVariant();
	C_BOOL *ss = Sel.pVariant() + Sel.varStart;
	C_Int32 dimst  = Sel.varStart;
	C_Int32 dimcnt = Sel.varEnd - Sel.varStart;
	return array_read(Var.Obj, &dimst, &dimcnt, &ss,
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0),
		P->nthread);
}

/// get if I32 is needed for genotypes or not
inline static bool get_geno_is_i32(const TParam *P, CApply_Variant_Geno &NodeVar)
{
	if  (P->use_raw == 0)
		return true;
	else if (P->use_raw == NA_INTEGER)
		return NodeVar.NeedIntType();
	else
		return false;
}

/// the parameters of read_geno_thread()
template<typename TYPE> struct COREARRAY_DLL_LOCAL TReadGeno
{
	/// the function reading the genotypes or dosages of a variant
	typedef void (CApply_Variant_Dosage::*TFunc)(TYPE *Base);
	TFunc Func;
	TYPE *Base;    ///< the output of the first selected variant
	ssize_t Size;  ///< the number of output values for each variant
	/// called by a thread
	static void Proc(CApply_Variant_Dosage &Var, C_Int64 idx, int, void *param)
	{
		const TReadGeno<TYPE> &pm = *(const TReadGeno<TYPE>*)param;
		(Var.*pm.Func)(pm.Base + idx * pm.Size);
	}
};

/// read the genotypes or dosages of all selected variants to 'base'
template<typename TYPE> static void read_geno_all(CFileInfo &File,
	CApply_Variant_Dosage &NodeVar, const TParam *P,
	typename TReadGeno<TYPE>::TFunc Func, TYPE *base, ssize_t size)
{
	if (P->nthread > 1)
	{
		TReadGeno<TYPE> pm;
		pm.Func = Func; pm.Base = base; pm.Size = size;
		bool truncated;
		{
			// an R error does not close the additional files, so no R function
			//     is called when 'threads' exists
			CGenoThreads threads(File, P->use_raw, P->nthread);
			threads.Run(TReadGeno<TYPE>::Proc, &pm);
			truncated = threads.RawTruncated();
		}
		if (truncated) Rf_warning("%s", WARN_RAW_GENO);
	} else {
		do {
			(NodeVar.*Func)(base);
			base += size;
		} while (NodeVar.Next());
	}
}

/// get genotypes from 'genotype/data'
static SEXP get_genotype(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, P->use_raw, false, false);
		// size to be allocated
		ssize_t SIZE = (ssize_t)nSample * File.Ploidy();
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(NEW_RAW(nVariant * SIZE));
			read_geno_all<C_UInt8>(File, NodeVar, P,
				&CApply_Variant_Dosage::ReadGenoData, RAW(rv_ans), SIZE);
		} else {
			rv_ans = PROTECT(NEW_INTEGER(nVariant * SIZE));
			read_geno_all<int>(File, NodeVar, P,
				&CApply_Variant_Dosage::ReadGenoData, INTEGER(rv_ans), SIZE);
		}
		// return R object
		SEXP dim = PROTECT(NEW_INTEGER(3));
		int *p = INTEGER(dim);
		p[0] = File.Ploidy(); p[1] = nSample; p[2] = nVariant;
		SET_DIM(rv_ans, dim);
		SET_DIMNAMES(rv_ans, R_Geno_Dim3_Name);
		UNPROTECT(2);
	}
	// output
	return rv_ans;
}

/// get phasing status from 'phase/data', TODO: optimize
static SEXP get_phase(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	TSelection &Sel = File.Selection();
	C_BOOL *ss[3] = { Sel.pVariant(), Sel.pSample(), NULL };
	if (Var.NDim == 3)
		ss[2] = NeedArrayTRUEs(Var.Dim[2]);
	return array_read(Var.Obj, NULL, NULL, ss,
		GDS_R_READ_DEFAULT_MODE | GDS_R_READ_ALLOW_SP_MATRIX |
		(P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0), P->nthread);
}

/// get a matrix of dosages from 'genotype/data'
static SEXP get_dosage_mat(CFileInfo &File, const TParam *P,
	TReadGeno<C_UInt8>::TFunc FuncRaw, TReadGeno<int>::TFunc FuncInt)
{
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, false, false);
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(Rf_allocMatrix(RAWSXP, nSample, nVariant));
			read_geno_all<C_UInt8>(File, NodeVar, P, FuncRaw, RAW(rv_ans),
				nSample);
		} else {
			rv_ans = PROTECT(Rf_allocMatrix(INTSXP, nSample, nVariant));
			read_geno_all<int>(File, NodeVar, P, FuncInt, INTEGER(rv_ans),
				nSample);
		}
		SET_DIMNAMES(rv_ans, R_Dosage_Name);
		UNPROTECT(1);
	}
	// output
	return rv_ans;
}

/// get dosage of reference allele from 'genotype/data'
static SEXP get_dosage(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_dosage_mat(File, (const TParam*)param,
		&CApply_Variant_Dosage::ReadDosage,
		&CApply_Variant_Dosage::ReadDosage);
}

/// get dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_alt(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_dosage_mat(File, (const TParam*)param,
		&CApply_Variant_Dosage::ReadDosageAlt,
		&CApply_Variant_Dosage::ReadDosageAlt);
}

/// get dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_alt2(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_dosage_mat(File, (const TParam*)param,
		&CApply_Variant_Dosage::ReadDosageAlt_p,
		&CApply_Variant_Dosage::ReadDosageAlt_p);
}

/// the parameters of the threads reading the non-zero dosages; TYPE is the type
///     of dosages, and TPACK is the type of (sample index << SHIFT | dosage)
template<typename TYPE, typename TPACK, int SHIFT>
	struct COREARRAY_DLL_LOCAL TReadGenoSp
{
	typename TReadGeno<TYPE>::TFunc Func;  ///< read the dosages of a variant
	ssize_t nSample;  ///< the number of selected samples
	TYPE NA;          ///< the missing value
	int *Num;         ///< the number of non-zeros for each variant
	vector< vector<TYPE> > Buf;   ///< the dosages of a variant for each thread
	vector< deque<TPACK> > Out;   ///< the non-zeros for each thread
	vector<size_t> Start;  ///< the index of the first non-zero of each thread
	double *x;        ///< dgCMatrix@x
	int *i;           ///< dgCMatrix@i

	/// called by a thread for the idx-th selected variant
	static void Proc(CApply_Variant_Dosage &Var, C_Int64 idx, int ith,
		void *param)
	{
		TReadGenoSp &pm = *(TReadGenoSp*)param;
		const TYPE *const g = &pm.Buf[ith][0];
		deque<TPACK> &out = pm.Out[ith];
		const size_t last = out.size();
		(Var.*pm.Func)(&pm.Buf[ith][0]);
		for (ssize_t j=0; j < pm.nSample; j++)
		{
			if (g[j] != 0)
			{
				out.push_back((TPACK(j) << SHIFT) |
					(TPACK(g[j]) & ((TPACK(1) << SHIFT) - 1)));
			}
		}
		pm.Num[idx] = out.size() - last;
	}

	/// called by a thread to fill dgCMatrix@x and dgCMatrix@i
	static void Fill(PdThread, int ith, void *param)
	{
		TReadGenoSp &pm = *(TReadGenoSp*)param;
		double *px = pm.x + pm.Start[ith];
		int *pi = pm.i + pm.Start[ith];
		deque<TPACK> &out = pm.Out[ith];
		for (typename deque<TPACK>::const_iterator p=out.begin(); p != out.end(); p++)
		{
			const TYPE g = TYPE(*p);
			*px++ = (g != pm.NA) ? g : NA_REAL;
			*pi++ = int(*p >> SHIFT);
		}
		deque<TPACK>().swap(out);  // release the memory
	}

	/// return a dgCMatrix object
	static SEXP Read(CFileInfo &File, typename TReadGeno<TYPE>::TFunc func,
		TYPE na, int nthread)
	{
		const ssize_t nVariant = File.VariantSelNum();
		TReadGenoSp pm;
		pm.Func = func; pm.NA = na;
		pm.nSample = File.SampleSelNum();
		// dgCMatrix@p
		SEXP p_r = PROTECT(NEW_INTEGER(nVariant+1));
		int *p = INTEGER(p_r);
		p[0] = 0; pm.Num = p + 1;
		{
			// an R error does not close the additional files, so no R function
			//     is called when 'threads' exists
			CGenoThreads threads(File, FALSE, nthread);
			nthread = threads.NumThread();
			pm.Buf.resize(nthread, vector<TYPE>(pm.nSample));
			pm.Out.resize(nthread);
			threads.Run(Proc, &pm);
		}
		vector< vector<TYPE> >().swap(pm.Buf);
		// the threads are in the order of variants
		size_t n = 0;
		for (int i=0; i < nthread; i++)
		{
			pm.Start.push_back(n);
			n += pm.Out[i].size();
		}
		if (n > 2147483647)
			throw ErrSeqArray("There are too many non-zeros in a sparse matrix.");
		for (ssize_t i=0; i < nVariant; i++) p[i+1] += p[i];
		// dgCMatrix@x & @i
		SEXP x_r = PROTECT(NEW_NUMERIC(n));
		SEXP i_r = PROTECT(NEW_INTEGER(n));
		pm.x = REAL(x_r); pm.i = INTEGER(i_r);
		if (nthread > 1)
			GDS_Parallel_RunThreads(Fill, &pm, nthread);
		else
			Fill(NULL, 0, &pm);
		// new dgCMatrix
		SEXP rv_ans = GDS_New_SpCMatrix2(x_r, i_r, p_r, pm.nSample, nVariant);
		UNPROTECT(3);
		return rv_ans;
	}
};

/// get a sparse matrix of dosages from 'genotype/data'
static SEXP get_dosage_sp_mat(CFileInfo &File, const TParam *P,
	TReadGeno<C_UInt8>::TFunc FuncRaw, TReadGeno<int>::TFunc FuncInt)
{
	const ssize_t nSample = File.SampleSelNum();
	if ((nSample <= 0) || (File.VariantSelNum() <= 0)) return R_NilValue;
	bool is_int;
	{
		CApply_Variant_Geno NodeVar(File, FALSE);
		is_int = NodeVar.NeedIntType();
	}
	if (!is_int && nSample<16777216)  // 2^24
	{
		return TReadGenoSp<C_UInt8, C_UInt32, 8>::Read(File, FuncRaw, NA_RAW,
			P->nthread);
	} else {
		return TReadGenoSp<int, C_UInt64, 32>::Read(File, FuncInt, NA_INTEGER,
			P->nthread);
	}
}

/// get sparse form of dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_sp(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_dosage_sp_mat(File, (const TParam*)param,
		&CApply_Variant_Dosage::ReadDosageAlt,
		&CApply_Variant_Dosage::ReadDosageAlt);
}

/// get sparse form of dosage of alternative allele(s), allow partial missing
static SEXP get_dosage_sp2(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_dosage_sp_mat(File, (const TParam*)param,
		&CApply_Variant_Dosage::ReadDosageAlt_p,
		&CApply_Variant_Dosage::ReadDosageAlt_p);
}

/// Read the selected alleles with multiple threads
struct COREARRAY_DLL_LOCAL TReadAllele
{
	/// called by the i-th thread for the idx-th selected variant, no R function
	///     should be called
	typedef void (*TProc)(const string &s, C_Int64 idx, int i, void *param);
	/// the variants read by a thread
	struct TPart
	{
		C_Int32 Start;  ///< the position of the first selected variant
		C_Int64 Idx;    ///< the index of the first one in the selected variants
		C_Int64 Count;  ///< the number of selected variants
	};
	vector<TPart> Parts;  ///< one for each thread
	const C_BOOL *Sel;    ///< the selection of variants
	C_Int32 End;          ///< the end of the selected variants
	TProc Proc;
	void *Param;

	/// called by each thread
	static void ThreadProc(PdAbstractArray node, int i, void *param)
	{
		const int BUF_SIZE = 1024;
		// not decompress the unselected variants if there are at least GAP ones
		const ptrdiff_t GAP = 65536;
		const TReadAllele &pm = *(const TReadAllele*)param;
		const C_BOOL *const end = pm.Sel + pm.End;
		const C_BOOL *p = pm.Sel + pm.Parts[i].Start;
		C_Int64 idx = pm.Parts[i].Idx, cnt = pm.Parts[i].Count;
		vector<string> buf(BUF_SIZE);
		while (cnt > 0)
		{
			// the selected ones in [p, last]
			const C_BOOL *last = p, *next;
			int n = 1;
			while (true)
			{
				next = VEC_BOOL_FIND_TRUE(last + 1, end);
				if ((n >= cnt) || (n >= BUF_SIZE) || (next - last > GAP)) break;
				last = next; n++;
			}
			C_Int32 st = p - pm.Sel, len = last - p + 1;
			GDS_Array_ReadDataEx(node, &st, &len, &p, &buf[0], svStrUTF8);
			for (int j=0; j < n; j++)
				(*pm.Proc)(buf[j], idx++, i, pm.Param);
			cnt -= n; p = next;
		}
	}

	/// call proc() for each of the selected variants with up to 'nthread'
	///     threads; return false without reading if there is only one thread
	static bool Run(CFileInfo &File, PdAbstractArray node, int nthread,
		TProc proc, void *param)
	{
		const C_Int64 n = File.VariantSelNum();
		if (nthread > n) nthread = n;
		if (nthread <= 1) return false;
		CThreadNodes nodes(node, nthread);
		nthread = nodes.NumThread();
		if (nthread <= 1) return false;
		// divide the selected variants evenly
		TReadAllele pm;
		pm.Sel = File.Selection().pVariant();
		pm.End = File.Selection().varEnd;
		pm.Proc = proc; pm.Param = param;
		const C_BOOL *p = pm.Sel + File.Selection().varStart;
		TPart v;
		v.Idx = 0;
		for (int i=0; i < nthread; i++)
		{
			v.Start = p - pm.Sel;
			v.Count = n * (i+1) / nthread - v.Idx;
			pm.Parts.push_back(v);
			for (C_Int64 k=v.Count; k > 0; k--)
				p = VEC_BOOL_FIND_TRUE(p + 1, pm.Sel + pm.End);
			v.Idx += v.Count;
		}
		nodes.Run(ThreadProc, &pm);
		return true;
	}
};


/// Get the selected alleles one by one in the main thread, which are loaded
///     by multiple threads before
class COREARRAY_DLL_LOCAL CAlleleList
{
public:
	enum TType { Full, Ref, Alt };

	CAlleleList(CFileInfo &File, PdAbstractArray node, TType type, int nthread):
		Type(type), Text((nthread > 1) ? nthread : 0),
		Reader(node, File.Selection().pVariant(), File.Selection().varStart,
			File.VariantSelNum())
	{
		if (!TReadAllele::Run(File, node, nthread, Append, this)) Text.clear();
		iText = Pos = 0;
		iBuf = nBuf = 0;
	}

	/// return the next one, or NULL if there is no more
	const char *Next()
	{
		if (!Text.empty())
		{
			while ((iText < Text.size()) && (Pos >= Text[iText].size()))
			{
				string().swap(Text[iText]);  // release the memory
				iText ++; Pos = 0;
			}
			if (iText >= Text.size()) return NULL;
			const char *s = Text[iText].c_str() + Pos;
			Pos += strlen(s) + 1;
			return s;
		} else {
			// only one thread
			if (iBuf >= nBuf)
			{
				Buffer.resize(1024);
				iBuf = 0; nBuf = Reader.Read(&Buffer[0], 1024);
				if (nBuf <= 0) return NULL;
			}
			string &s = Buffer[iBuf++];
			size_t n;
			const char *p = Trim(s.c_str(), n);
			s[p - s.c_str() + n] = 0;
			return p;
		}
	}

private:
	TType Type;
	vector<string> Text;  ///< null-terminated strings loaded by each thread
	size_t iText, Pos;    ///< the current position in Text
	CVectorRead<string> Reader;  ///< used if there is only one thread
	vector<string> Buffer;       ///< used with Reader
	int iBuf, nBuf;              ///< used with Reader

	/// get the reference or alternative allele(s), and its length
	const char *Trim(const char *s, size_t &n) const
	{
		if (Type != Full)
		{
			const char *p = s;
			while (*p!=',' && *p!=0) p++;
			if (Type == Ref) { n = p - s; return s; }
			s = (*p == ',') ? p+1 : p;
		}
		n = strlen(s);
		return s;
	}

	/// called by the i-th thread
	static void Append(const string &s, C_Int64 idx, int i, void *param)
	{
		CAlleleList &obj = *(CAlleleList*)param;
		size_t n;
		const char *p = obj.Trim(s.c_str(), n);
		obj.Text[i].append(p, n).push_back(0);
	}
};


/// called by a thread for the number of alleles of the idx-th selected variant
static void get_num_allele_thread(const string &s, C_Int64 idx, int, void *param)
{
	((int*)param)[idx] = GetNumOfAllele(s.c_str());
}

/// get the number of alleles for each variant
static SEXP get_num_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_INTEGER(num));
	int *p = INTEGER(rv_ans);
	if (!TReadAllele::Run(File, Var.Obj, P->nthread, get_num_allele_thread, p))
	{
		CVectorRead<string> D(Var.Obj, Sel.pVariant(), Sel.varStart, num);
		vector<string> buffer(1024);
		int n;
		while ((n = D.Read(&buffer[0], 1024)) > 0)
		{
			for (int i=0; i < n; i++)
				*p++ = GetNumOfAllele(buffer[i].c_str());
		}
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the reference or alternative allele(s)
static SEXP get_allele(CFileInfo &File, TVarMap &Var, void *param,
	CAlleleList::TType type)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = PROTECT(NEW_CHARACTER(File.VariantSelNum()));
	CAlleleList List(File, Var.Obj, type, P->nthread);
	R_xlen_t k = 0;
	while (const char *s = List.Next())
		SET_STRING_ELT(rv_ans, k++, Rf_mkChar(s));
	UNPROTECT(1);
	return rv_ans;
}

/// get reference allele
static SEXP get_ref_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_allele(File, Var, param, CAlleleList::Ref);
}

/// get alternative allele
static SEXP get_alt_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	return get_allele(File, Var, param, CAlleleList::Alt);
}

/// get the combination of chromosome and position ($chrom_pos)
static SEXP get_chrom_pos(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		// selected positions
		SEXP Pos = PROTECT(read_position(File, ((const TParam*)param)->nthread));
		const int *pos = INTEGER(Pos);
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		char buf[1024] = { 0 };
		for (; n > 0; i++)
		{
			if (*s++)
			{
				snprintf(buf, sizeof(buf), "%s:%d", Chrom[i].c_str(), pos[p]);
				SET_STRING_ELT(rv_ans, p++, Rf_mkChar(buf));
				n--;
			}
		}
		UNPROTECT(1);
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the combination of chromosome and position ($chrom_pos2)
static SEXP get_chrom_pos2(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		// selected positions
		SEXP Pos = PROTECT(read_position(File, ((const TParam*)param)->nthread));
		const int *pos = INTEGER(Pos);
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		char buf1[1024] = { 0 };
		char buf2[1024] = { 0 };
		char *p1 = buf1, *p2 = buf2;
		int dup = 0;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const char *chr = Chrom[i].c_str();
				snprintf(p1, sizeof(buf1), "%s:%d", chr, pos[p]);
				if (strcmp(p1, p2) == 0)
				{
					dup ++;
					snprintf(p1, sizeof(buf1), "%s:%d_%d", chr, pos[p], dup);
					SET_STRING_ELT(rv_ans, p++, Rf_mkChar(p1));
				} else {
					char *tmp;
					tmp = p1; p1 = p2; p2 = tmp;
					SET_STRING_ELT(rv_ans, p++, Rf_mkChar(p2));
					dup = 0;
				}
				n--;
			}
		}
		UNPROTECT(1);
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the combination of chromosome, position and allele ($chrom_pos_allele)
static SEXP get_chrom_pos_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	CChromIndex &Chrom = File.Chromosome();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(File.VariantSelNum()));
	// selected positions
	SEXP Pos = PROTECT(read_position(File, P->nthread));
	const int *PosSel = INTEGER(Pos);
	CAlleleList List(File, Var.Obj, CAlleleList::Full, P->nthread);
	const C_BOOL *const sel = File.Selection().pVariant();
	const C_BOOL *psel = sel + File.Selection().varStart;
	char strbuf[8192] = { 0 };
	R_xlen_t k = 0;
	while (const char *allele = List.Next())
	{
		while (!*psel) psel++;
		size_t j = (psel++) - sel;
		const int m = snprintf(strbuf, sizeof(strbuf), "%s:%d_",
			Chrom[j].c_str(), PosSel[k]);
		// replace commas with underscores
		char *p = strbuf + m, *end = strbuf + sizeof(strbuf) - 1;
		for (; *allele && (p < end); allele++)
			*p++ = (*allele != ',') ? *allele : '_';
		*p = 0;
		SET_STRING_ELT(rv_ans, k++, Rf_mkChar(strbuf));
	}
	UNPROTECT(2);
	return rv_ans;
}

/// get the indices of selected samples ($sample_index)
static SEXP get_sample_index(CFileInfo &File, TVarMap &Var, void *param)
{
	ssize_t num = File.SampleSelNum();
	SEXP rv_ans = NEW_INTEGER(num);
	int *p = INTEGER(rv_ans), i = 0;
	const C_BOOL *s = File.Selection().pSample();
	while (num > 0)
		if (s[i++]) { *p++ = i; num--; }
	return rv_ans;
}

/// get the indices of selected variants ($variant_index)
static SEXP get_variant_index(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = NEW_INTEGER(num);
	int *p = INTEGER(rv_ans), i = Sel.varStart;
	const C_BOOL *s = Sel.pVariant();
	while (num > 0)
		if (s[i++]) { *p++ = i; num--; }
	return rv_ans;
}

/// convert to a list
static SEXP get_list(SEXP len, SEXP val, size_t elmsize, bool is_factor)
{
	const int n = Rf_length(len);
	SEXP rv_ans = PROTECT(NEW_LIST(n));
	int *psel = INTEGER(len);
	size_t d2 = elmsize, pt = 0;
	SEXP ZeroLen = NULL;
	for (int i=0; i < n; i++)
	{
		size_t nn = psel[i] * d2;
		SEXP vv;
		if (nn <= 0)
		{
			if (!ZeroLen)
			{
				ZeroLen = Rf_allocVector(TYPEOF(val), 0);
				if (is_factor)
				{
					SET_CLASS(ZeroLen, GET_CLASS(val));
					SET_LEVELS(ZeroLen, GET_LEVELS(val));
				}
			}
			vv = ZeroLen;
		} else {
			if (elmsize <= 1)
				vv = Rf_allocVector(TYPEOF(val), nn);
			else
				vv = Rf_allocMatrix(TYPEOF(val), elmsize, psel[i]);
			if (is_factor)
			{
				SET_CLASS(vv, GET_CLASS(val));
				SET_LEVELS(vv, GET_LEVELS(val));
			}
		}
		SET_ELEMENT(rv_ans, i, vv);
		if (nn > 0)
		{
			switch (TYPEOF(val))
			{
			case INTSXP:
				memcpy(INTEGER(vv), &INTEGER(val)[pt], sizeof(int)*nn);
				break;
			case REALSXP:
				memcpy(REAL(vv), &REAL(val)[pt], sizeof(double)*nn);
				break;
			case LGLSXP:
				memcpy(LOGICAL(vv), &LOGICAL(val)[pt], sizeof(int)*nn);
				break;
			case STRSXP:
				for (size_t i=0; i < nn; i++)
					SET_STRING_ELT(vv, i, STRING_ELT(val, pt+i));
				break;
			case RAWSXP:
				memcpy(RAW(vv), &RAW(val)[pt], nn);
				break;
			default:
				throw ErrSeqArray("Not support data type when '.tolist=TRUE'.");
			}
			pt += nn;
		}
	}
	return rv_ans;
}


extern "C"
{
	// .List_IRanges_value
	SEXP OBJ_CompressedList = NULL;
	// as(, "List")
	SEXP LANG_AS_LIST = NULL;
}

/// create a S4Vectors::List object
inline static SEXP as_s4vectors_list(SEXP x)
{
	// LANG_AS_LIST = quote(as(object, "List"))
	SEXP epr = PROTECT(LANG_AS_LIST);
	// set parameters
	SETCADR(epr, x);   // parameter: object
	// call
	SEXP rv = PROTECT(Rf_eval(epr, R_GlobalEnv));
	// free
	SETCADR(epr, R_NilValue);   // parameter: object
	// output
	UNPROTECT(2);
	return rv;
}

/// convert to a compressed list in IRanges
static SEXP get_list2(SEXP len, SEXP val, bool is_factor)
{
	// get data type
	int type_idx = -1;
	switch (TYPEOF(val))
	{
		case LGLSXP:  type_idx = 0; break;
		case INTSXP:  type_idx = 1; break;
		case REALSXP: type_idx = 2; break;
		case STRSXP:  type_idx = 3; break;
		case RAWSXP:  type_idx = 4; break;
		default:
			throw ErrSeqArray("Not support data type when '.tolist=NA'.");
	}
	if (is_factor) type_idx = 5;
	// new object
	SEXP rv_ans = Rf_duplicate(VECTOR_ELT(OBJ_CompressedList, type_idx));
	PROTECT(rv_ans);
	// set @unlistData (OBJ_CompressedList[6]="unlistData")
	R_do_slot_assign(rv_ans, VECTOR_ELT(OBJ_CompressedList, 6), val);
	// get @partitioning (OBJ_CompressedList[7]="partitioning")
	SEXP pt = R_do_slot(rv_ans, VECTOR_ELT(OBJ_CompressedList, 7));
	// set @partitioning@end (OBJ_CompressedList[8]="end")
	const int n = Rf_length(len);
	SEXP end = PROTECT(NEW_INTEGER(n));
	const int *s = INTEGER(len);
	int *p = INTEGER(end), ed = 0;
	for (int i=0; i < n; i++) p[i] = (ed += s[i]);
	R_do_slot_assign(pt, VECTOR_ELT(OBJ_CompressedList, 8), end);
	UNPROTECT(1);
	// output
	return rv_ans;
}

/// get data from annotation/info/VARIABLE, TODO
static SEXP get_info(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	const C_UInt32 UseMode =
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0);

	SEXP rv_ans = R_NilValue;
	TSelection &Sel = File.Selection();
	CIndex &V = Var.Index;
	if (!V.HasIndex() || (P->padNA==TRUE && V.IsFixedOne()))
	{
		// no index or fixed-one
		Sel.GetStructVariant();
		C_BOOL *ss[2] = { Sel.pVariant()+Sel.varStart, NULL };
		if (Var.NDim == 2)
			ss[1] = NeedArrayTRUEs(Var.Dim[1]);
		C_Int32 dimst[2]  = { C_Int32(Sel.varStart), 0 };
		C_Int32 dimcnt[2] = { C_Int32(Sel.varEnd-Sel.varStart), Var.Dim[1] };
		rv_ans = array_read(Var.Obj, dimst, dimcnt, ss, UseMode, P->nthread);
		if (Var.IsBit1)
		{
			PROTECT(rv_ans);
			rv_ans = AS_LOGICAL(rv_ans);
			UNPROTECT(1);
		}
	} else {
		// with index
		int var_start, var_count;
		vector<C_BOOL> var_sel;
		// get var_start, var_count, var_sel
		SEXP I32 = PROTECT(V.GetLen_Sel(Sel.pVariant(), var_start, var_count,
			var_sel));

		C_BOOL *ss[2] = { &var_sel[0], NULL };
		C_Int32 dimst[2]  = { var_start, 0 };
		C_Int32 dimcnt[2] = { var_count, 0 };
		if (Var.NDim == 2)
		{
			GDS_Array_GetDim(Var.Obj, dimcnt, 2);
			dimcnt[0] = var_count;
			ss[1] = NeedArrayTRUEs(dimcnt[1]);
		}
		SEXP val = PROTECT(array_read(Var.Obj, dimst, dimcnt, ss, UseMode,
			P->nthread));
		if (Var.IsBit1)
		{
			UNPROTECT(1);
			val = AS_LOGICAL(val);
			PROTECT(val);
		}
		// whether it is a factor variable or not
		const bool is_factor = Rf_isFactor(val) != FALSE;

		if (P->padNA==TRUE && V.ValLenMax()==1 && Var.NDim==1)
		{
			// can be flatten
			int *psel = INTEGER(I32);
			size_t n = Rf_length(I32);
			rv_ans = PROTECT(Rf_allocVector(TYPEOF(val), n));
			switch (TYPEOF(val))
			{
			case INTSXP:
				{
					int *p = INTEGER(rv_ans), *s = INTEGER(val);
					for (size_t i=0; i < n; i++)
						p[i] = (psel[i]) ? (*s++) : NA_INTEGER;
					if (is_factor)
					{
						SET_CLASS(rv_ans, GET_CLASS(val));
						SET_LEVELS(rv_ans, GET_LEVELS(val));
					}
					break;
				}
			case REALSXP:
				{
					double *p = REAL(rv_ans), *s = REAL(val);
					for (size_t i=0; i < n; i++)
						p[i] = (psel[i]) ? (*s++) : R_NaN;
					break;
				}
			case LGLSXP:
				{
					int *p = LOGICAL(rv_ans), *s = LOGICAL(val);
					for (size_t i=0; i < n; i++)
						p[i] = (psel[i]) ? (*s++) : NA_LOGICAL;
					break;
				}
			case STRSXP:
				{
					size_t s = 0;
					for (size_t i=0; i < n; i++)
					{
						SET_STRING_ELT(rv_ans, i,
							(psel[i]) ? STRING_ELT(val, s++) : NA_STRING);
					}
					break;
				}
			case RAWSXP:
				{
					Rbyte *p = RAW(rv_ans), *s = RAW(val);
					for (size_t i=0; i < n; i++)
						p[i] = (psel[i]) ? (*s++) : 0xFF;
					break;
				}
			default:
				throw ErrSeqArray("Not support data type for .padNA=TRUE.");
			}
		} else if (P->tolist)  // TRUE or NA
		{
			// convert to a list
			size_t d2 = (Var.NDim < 2) ? 1 : dimcnt[1];
			if ((P->tolist == TRUE) || (d2 != 1))
			{
				rv_ans = get_list(I32, val, d2, is_factor);
				if (P->tolist == NA_INTEGER)
					rv_ans = as_s4vectors_list(rv_ans);
			} else
				rv_ans = get_list2(I32, val, is_factor);
		} else {
			// create `list(length, data)`
			rv_ans = PROTECT(NEW_LIST(2));
			SET_ELEMENT(rv_ans, 0, I32);
			SET_ELEMENT(rv_ans, 1, val);
			SET_NAMES(rv_ans, R_Data_Name);
			SET_CLASS(rv_ans, R_Data_ListClass);
		}
		UNPROTECT(3);
	}
	// output
	return rv_ans;
}

/// set the dimnames of a dense or sparse matrix
static void set_dimnames(SEXP x, SEXP dimnames)
{
	if (Rf_isS4(x))
	{
		// sparse matrix (e.g., dgCMatrix), set the slot 'Dimnames'
		PROTECT(x);
		SEXP nm = Rf_install("Dimnames");
		if (R_has_slot(x, nm))
			R_do_slot_assign(x, nm, dimnames);
		UNPROTECT(1);
	} else if (XLENGTH(x) > 0)
		SET_DIMNAMES(x, dimnames);
}

/// get data from annotation/format/VARIABLE, TODO
static SEXP get_format(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	const C_UInt32 UseMode =
		GDS_R_READ_DEFAULT_MODE | GDS_R_READ_ALLOW_SP_MATRIX |
		(P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0);

	SEXP rv_ans = R_NilValue;
	TSelection &Sel = File.Selection();
	Sel.GetStructVariant();
	CIndex &V = Var.Index;
	if (!V.HasIndex() || (P->padNA==TRUE && V.IsFixedOne()))
	{
		// no index or fixed-one
		Sel.GetStructVariant();
		C_BOOL *ss[2] = { Sel.pVariant()+Sel.varStart, Sel.pSample() };
		C_Int32 dimst[2]  = { C_Int32(Sel.varStart), 0 };
		C_Int32 dimcnt[2] = { C_Int32(Sel.varEnd-Sel.varStart), Var.Dim[1] };
		rv_ans = array_read(Var.Obj, dimst, dimcnt, ss, UseMode, P->nthread);
		set_dimnames(rv_ans, R_Data_Dim2_Name);

	} else {
		int var_start, var_count;
		vector<C_BOOL> var_sel;
		SEXP I32 = PROTECT(V.GetLen_Sel(Sel.pVariant(), var_start, var_count,
			var_sel));

		C_BOOL *ss[2] = { &var_sel[0], Sel.pSample() };
		C_Int32 dimst[2]  = { var_start, 0 };
		C_Int32 dimcnt[2];
		GDS_Array_GetDim(Var.Obj, dimcnt, 2);
		dimcnt[0] = var_count;

		if (!P->tolist)
		{
			PROTECT(rv_ans = NEW_LIST(2));
				SET_ELEMENT(rv_ans, 0, I32);
				SEXP DAT = array_read(Var.Obj, dimst, dimcnt, ss, UseMode,
					P->nthread);
				SET_ELEMENT(rv_ans, 1, DAT);
				SET_NAMES(rv_ans, R_Data_Name);
				set_dimnames(DAT, R_Data_Dim2_Name);
				SET_CLASS(rv_ans, R_Data_ListClass);
			UNPROTECT(2);
		} else {
			SEXP val = PROTECT(array_read(Var.Obj, dimst, dimcnt, ss, UseMode,
				P->nthread));
			const int n = Rf_length(I32);
			int *psel = INTEGER(I32);
			if (Rf_isS4(val))
			{
				// sparse matrix (dgCMatrix), split the columns into a list of
				//   sparse matrices
				const double *px = REAL(R_do_slot(val, Rf_install("x")));
				const int *pi = INTEGER(R_do_slot(val, Rf_install("i")));
				const int *pp = INTEGER(R_do_slot(val, Rf_install("p")));
				const int nrow = INTEGER(R_do_slot(val, Rf_install("Dim")))[0];
				rv_ans = PROTECT(NEW_LIST(n));
				for (int i=0, col=0; i < n; col+=psel[i], i++)
				{
					const int st = pp[col], nx = pp[col+psel[i]] - st;
					SEXP x_r = PROTECT(NEW_NUMERIC(nx));
					SEXP i_r = PROTECT(NEW_INTEGER(nx));
					SEXP p_r = PROTECT(NEW_INTEGER(psel[i]+1));
					memcpy(REAL(x_r), px+st, sizeof(double)*nx);
					memcpy(INTEGER(i_r), pi+st, sizeof(int)*nx);
					int *p = INTEGER(p_r);
					for (int j=0; j <= psel[i]; j++) p[j] = pp[col+j] - st;
					SET_ELEMENT(rv_ans, i,
						GDS_New_SpCMatrix2(x_r, i_r, p_r, nrow, psel[i]));
					UNPROTECT(3);
				}
				UNPROTECT(3);
				return rv_ans;
			}
			// check
			switch (TYPEOF(val))
			{
				case INTSXP: case REALSXP: case LGLSXP:
				case STRSXP: case RAWSXP:
					break;
				default:
					throw ErrSeqArray("Not support data type for .tolist=TRUE.");
			}
			// convert to a list
			rv_ans = PROTECT(NEW_LIST(n));
			size_t d2 = File.SampleSelNum(), pt = 0;
			SEXP ZeroLen = NULL;
			for (int i=0; i < n; i++)
			{
				SEXP vv;
				size_t nn = psel[i] * d2;
				if (psel[i] <= 0)
				{
					if (!ZeroLen) ZeroLen = Rf_allocMatrix(TYPEOF(val), d2, 0);
					vv = ZeroLen;
				} else {
					vv = Rf_allocMatrix(TYPEOF(val), d2, psel[i]);
				}
				SET_ELEMENT(rv_ans, i, vv);
				if (nn > 0)
				{
					switch (TYPEOF(val))
					{
					case INTSXP:
						memcpy(INTEGER(vv), &INTEGER(val)[pt], sizeof(int)*nn);
						break;
					case REALSXP:
						memcpy(REAL(vv), &REAL(val)[pt], sizeof(double)*nn);
						break;
					case LGLSXP:
						memcpy(LOGICAL(vv), &LOGICAL(val)[pt], sizeof(int)*nn);
						break;
					case STRSXP:
						for (size_t i=0; i < nn; i++)
							SET_STRING_ELT(vv, i, STRING_ELT(val, pt+i));
						break;
					case RAWSXP:
						memcpy(RAW(vv), &RAW(val)[pt], nn);
						break;
					}
					pt += nn;
				}
			}
			UNPROTECT(3);
		}
	}
	// output
	return rv_ans;
}

/// get data from R objects
static SEXP get_env_R(CFileInfo &File, TVarMap &Var, void *param)
{
	const char *varnm = Var.Name.c_str();
	SEXP Env = ((TParam*)param)->Env, rv_ans, x;
	rv_ans = x = R_NilValue;
	if (!Rf_isNull(Env))
	{
		if (Rf_isEnvironment(Env))
		{
			SEXP sym = Rf_install(varnm);
			if (R_existsVarInFrame(Env, sym))
				x = Rf_eval(sym, Env);
		} else if (Rf_isVectorList(Env))
			x = RGetListElement(Env, varnm);
	}
	if (Rf_isNull(x))
		throw ErrSeqArray("No variable '%s' in the enviroment or list.", varnm);
	if (!Rf_isVector(x))
		throw ErrSeqArray("'%s' should be a vector.", varnm);
	if (Rf_length(x) != File.VariantNum())
		throw ErrSeqArray("'length(%s)' should be the same as the number of variants.", varnm);

	TSelection &Sel = File.Selection();
	int n = File.VariantSelNum();
	if (n != File.VariantNum())
	{
		int nprot = 1;
		PROTECT(x);
		if (Rf_isInteger(x))
		{
			rv_ans = PROTECT(NEW_INTEGER(n)); nprot++;
			int *b = INTEGER(x), *p = INTEGER(rv_ans);
			size_t i = Sel.varStart;
			C_BOOL *s = Sel.pVariant();
			for (; n > 0; i++)
				if (s[i]) { *p++ = b[i]; n--; }
		} else if (Rf_isLogical(x))
		{
			rv_ans = PROTECT(NEW_LOGICAL(n)); nprot++;
			int *b = INTEGER(x), *p = INTEGER(rv_ans);
			size_t i = Sel.varStart;
			C_BOOL *s = Sel.pVariant();
			for (; n > 0; i++)
				if (s[i]) { *p++ = b[i]; n--; }
		} else if (Rf_isReal(x))
		{
			rv_ans = PROTECT(NEW_NUMERIC(n)); nprot++;
			double *b = REAL(x), *p = REAL(rv_ans);
			size_t i = Sel.varStart;
			C_BOOL *s = Sel.pVariant();
			for (; n > 0; i++)
				if (s[i]) { *p++ = b[i]; n--; }
		} else if (Rf_isString(x))
		{
			rv_ans = PROTECT(NEW_CHARACTER(n)); nprot++;
			size_t p=0, i=Sel.varStart;
			C_BOOL *s = Sel.pVariant();
			for (; n > 0; i++)
			{
				if (s[i])
				{
					SET_STRING_ELT(rv_ans, p++, STRING_ELT(x, i));
					n--;
				}
			}
		} else {
			throw ErrSeqArray("No implementation, ask the package maintainer.");
		}
		UNPROTECT(nprot);
	} else {
		rv_ans = x;
	}
	return rv_ans;
}


/// get TVarMap from a variable name, the index of an INFO or FORMAT variable is
///     read with up to 'num_thread' threads
COREARRAY_DLL_LOCAL TVarMap &VarGetStruct(CFileInfo &File, const string &name,
	int num_thread)
{
	// find variable
	map<string, TVarMap> &VarMap = File.VarMap();
	map<string, TVarMap>::iterator it = VarMap.find(name);
	if (it == VarMap.end())
	{
		// if it is not initialized
		TVarMap vm;
		if (name == VAR_SAMP_ID)
		{
			vm.Init(File, name, get_sample_1d);
			CHECK_SAMPLE_DIMENSION
		} else if (name == VAR_POSITION)
		{
			vm.Init(File, name, get_position);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM)
		{
			vm.Init(File, name, get_chrom);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name==VAR_ID || name==VAR_ALLELE || name==VAR_ANNOT_ID ||
			name==VAR_ANNOT_QUAL || name==VAR_ANNOT_FILTER)
		{
			vm.Init(File, name, get_data_1d);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_GENOTYPE)
		{
			vm.Init(File, "genotype/data", get_genotype);
		} else if (name == VAR_GENO_INDEX)
		{
			vm.Init(File, "genotype/@data", get_data_1d);  // TODO
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_PHASE)
		{
			vm.Init(File, "phase/data", get_phase);
			if ((vm.NDim < 2) || (vm.NDim > 3) ||
					(vm.Dim[0] != File.VariantNum()) ||
					(vm.Dim[1] != File.SampleNum()))
				throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
		} else
		// ===========================================================
		// internally generated variables
		if (name == VAR_CHROM_RLE)
		{
			vm.Init(File, VAR_CHROM, get_chrom_rle);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_DOSAGE)
		{
			vm.Func = get_dosage;
		} else if (name == VAR_DOSAGE_ALT)
		{
			vm.Func = get_dosage_alt;
		} else if (name == VAR_DOSAGE_ALT2)
		{
			vm.Func = get_dosage_alt2;
		} else if (name == VAR_DOSAGE_SP)
		{
			vm.Func = get_dosage_sp;
		} else if (name == VAR_DOSAGE_SP2)
		{
			vm.Func = get_dosage_sp2;
		} else if (name == VAR_NUM_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_num_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_REF_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_ref_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_ALT_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_alt_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS)
		{
			vm.Init(File, VAR_CHROM, get_chrom_pos);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS2)
		{
			vm.Init(File, VAR_CHROM, get_chrom_pos2);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_chrom_pos_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_SAMPLE_INDEX)
		{
			vm.Func = get_sample_index;
		} else if (name == VAR_VARIANT_INDEX)
		{
			vm.Func = get_variant_index;
		} else 
		// ===========================================================
		// annotation info
		if (strncmp(name.c_str(), "annotation/info/", 16) == 0)
		{
			if (name.find('@') == string::npos)
			{
				vm.InitWtIndex(File, name, get_info, num_thread);
				if ((vm.NDim != 1) && (vm.NDim != 2))
					throw ErrSeqArray(ERR_DIM, name.c_str());
			} else {
				vm.Init(File, name, get_data_1d);  // TODO
				CHECK_VARIANT_ONE_DIMENSION
			}
		} else
		// ===========================================================
		// annotation format
		if (strncmp(name.c_str(), "annotation/format/@", 19) == 0)
		{
			string name2(name);
			name2.erase(18, 1).append("/@data");
			vm.Init(File, name2, get_data_1d);  // TODO
			CHECK_VARIANT_ONE_DIMENSION
		} else if (strncmp(name.c_str(), "annotation/format/", 18) == 0)
		{
			vm.InitWtIndex(File, name + "/data", get_format, num_thread);
			if (vm.NDim != 2)
				throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
		} else
		// ===========================================================
		// annotation sample
		if (strncmp(name.c_str(), "sample.annotation/", 18) == 0)
		{
			vm.Init(File, name, get_sample_1d);
			CHECK_SAMPLE_DIMENSION
		} else
		// ===========================================================
		// R variables in the environment or list
		if (name[0]=='$' && name[1]==':')
		{
			vm.Name.assign(name.c_str() + 2);
			vm.Func = get_env_R;
		} else
		// ===========================================================
		// invalid variable name
		{
			throw ErrSeqArray(
				"'%s' is not a valid variable name. See ?seqGetData",
				name.c_str());
		}

		VarMap[name] = vm;
		it = VarMap.find(name);
	}
	return it->second;
}


/// get data from a SeqArray GDS file with up to 'nthread' threads
static SEXP VarGetData(CFileInfo &File, const string &name, int use_raw,
	int padNA, int tolist, SEXP Env, int nthread=1)
{
	TVarMap &vm = VarGetStruct(File, name, nthread);
	if (vm.Obj)
	{
		PdGDSObj node;
		int node_id;
		if (GDS_Node_Load(vm.Obj, vm.ObjID, name.c_str(), File.File(),
			&node, &node_id))
		{
			vm.Obj = node;
			vm.ObjID = node_id;
		}
	}
	TParam param(use_raw, padNA, tolist, Env, nthread);
	return (*vm.Func)(File, vm, &param);
}

}


// =======================================================================

using namespace SeqArray;

extern "C"
{

/// Get data from a working space
COREARRAY_DLL_EXPORT SEXP SEQ_GetData(SEXP gdsfile, SEXP var_name, SEXP UseRaw,
	SEXP PadNA, SEXP ToList, SEXP Env, SEXP num_thread)
{
	// var.name
	if (!Rf_isString(var_name))
		Rf_error("'var.name' should be character.");
	const int nlen = RLength(var_name);
	// .useraw
	if (TYPEOF(UseRaw) != LGLSXP)
		Rf_error("'.useraw' must be logical.");
	const int use_raw = Rf_asLogical(UseRaw);
	// .padNA
	const int padNA = Rf_asLogical(PadNA);
	if (padNA == NA_LOGICAL)
		Rf_error("'.padNA' must be TRUE or FALSE.");
	// .tolist
	if (!Rf_isLogical(ToList) || Rf_length(ToList)!=1)
		Rf_error("'.tolist' must be TRUE, FALSE or NA.");
	const int tolist = Rf_asLogical(ToList);
	// .envir
	if (!Rf_isNull(Env))
	{
		if (!Rf_isEnvironment(Env) && !Rf_isVectorList(Env))
			Rf_error("'envir' should be an environment and list object.");
	}
	// nthread
	const int nthread = Rf_asInteger(num_thread);
	// if var.name = character()
	if (nlen <= 0) return R_NilValue;

	COREARRAY_TRY
		// File information
		CFileInfo &File = GetFileInfo(gdsfile);
		// Get data
		if (nlen == 1)
		{
			rv_ans = VarGetData(File, CHAR(STRING_ELT(var_name, 0)), use_raw,
				padNA, tolist, Env, nthread);
		} else {
			rv_ans = PROTECT(NEW_LIST(nlen));
			for (int i=0; i < nlen; i++)
			{
				SET_VECTOR_ELT(rv_ans, i,
					VarGetData(File, CHAR(STRING_ELT(var_name, i)), use_raw,
					padNA, tolist, Env, nthread));
			}
			SEXP nm = Rf_getAttrib(var_name, R_NamesSymbol);
			if (nm == R_NilValue) nm = var_name;
			Rf_setAttrib(rv_ans, R_NamesSymbol, nm);
			UNPROTECT(1);
		}
	COREARRAY_CATCH
}


COREARRAY_DLL_LOCAL extern const char *Txt_Apply_VarIdx[];


/// Apply functions over variants in block
COREARRAY_DLL_EXPORT SEXP SEQ_BApply_Variant(SEXP gdsfile, SEXP var_name,
	SEXP FUN, SEXP as_is, SEXP var_index, SEXP param, SEXP rho)
{
	// bsize
	int bsize = Rf_asInteger(RGetListElement(param, "bsize"));
	if (bsize < 1)
		Rf_error("'bsize' must be >= 1.");
	// .useraw
	SEXP pam_use_raw = RGetListElement(param, "useraw");
	if (!Rf_isLogical(pam_use_raw))
		Rf_error("'.useraw' must be TRUE, FALSE or NA.");
	int use_raw_flag = Rf_asLogical(pam_use_raw);
	// .padNA
	int padNA = Rf_asLogical(RGetListElement(param, "padNA"));
	if (padNA == NA_LOGICAL)
		Rf_error("'.padNA' must be TRUE or FALSE.");
	// .tolist (it could be NA)
	int tolist = Rf_asLogical(RGetListElement(param, "tolist"));
	// .progress
	int prog_flag = Rf_asLogical(RGetListElement(param, "progress"));
	if (prog_flag == NA_LOGICAL)
		Rf_error("'.progress' must be TRUE or FALSE.");
	SEXP prog_file = RGetListElement(param, "progressfile");

	COREARRAY_TRY

		// File information
		CFileInfo &File = GetFileInfo(gdsfile);
		File.VarMap().clear();

		// Selection
		TSelection &Selection = File.Selection();

		// the number of selected variants
		int nVariant = File.VariantSelNum();
		if (nVariant <= 0)
		{
			const char *s = CHAR(STRING_ELT(as_is, 0));
			if (strcmp(s, "list")==0 || strcmp(s, "unlist")==0)
			{
				return NEW_LIST(0);
			} else {
				return R_NilValue;
			}
		}

		// the number of data blocks
		int NumBlock = nVariant / bsize;
		if (nVariant % bsize) NumBlock ++;

		// the number of calling PROTECT
		int nProtected = 0;

		// as.is
		Rconnection OutputConn = NULL;
		PdGDSObj OutputGDS = NULL;
		int DatType;
		if (Rf_inherits(as_is, "connection"))
		{
			OutputConn = R_GetConnection(as_is);
			DatType = 2;
		} else if (Rf_inherits(as_is, "gdsn.class"))
		{
			OutputGDS = GDS_R_SEXP2Obj(as_is, FALSE);
			DatType = 3;
		} else {
			const char *s = CHAR(STRING_ELT(as_is, 0));
			if (strcmp(s, "list")==0 || strcmp(s, "unlist")==0)
			{
				DatType = 1;
				rv_ans = PROTECT(NEW_LIST(NumBlock)); nProtected ++;
			} else {
				DatType = 0;
			}
		}

		// rho environment
		if (!Rf_isEnvironment(rho))
			throw ErrSeqArray("'rho' should be an environment");

		// var.index
		int VarIdx = MatchText(CHAR(STRING_ELT(var_index, 0)), Txt_Apply_VarIdx);
		if (VarIdx < 0)
			throw ErrSeqArray("'var.index' is not valid!");
		SEXP R_Index = R_NilValue;
		if (VarIdx > 0)
		{
			PROTECT(R_Index = NEW_INTEGER(1));
			nProtected ++;
		}

		// calling
		SEXP R_fcall = R_NilValue;
		SEXP R_call_param = R_NilValue;
		int num_var = RLength(var_name);
		if (num_var > 1)
		{
			PROTECT(R_call_param = NEW_LIST(num_var));
			nProtected ++;
			// set name to R_call_param
			SET_NAMES(R_call_param, GET_NAMES(var_name));
			// make a call function
			if (VarIdx > 0)
			{
				PROTECT(R_fcall = LCONS(FUN, LCONS(R_Index,
					LCONS(R_call_param, LCONS(R_DotsSymbol, R_NilValue)))));
				nProtected ++;
			} else {
				PROTECT(R_fcall = LCONS(FUN,
					LCONS(R_call_param, LCONS(R_DotsSymbol, R_NilValue))));
				nProtected ++;
			}
		}


		// local selection
		TSelection &Sel = File.Push_Selection(true, false);
		Sel.ClearStructVariant();
		memset(Sel.pVariant(), 0, File.VariantNum());

		// the base selection 'Selection' is packed in bit vectors after being
		// pushed to the stack, use Selection.NextSelVariant() to access it
		const size_t nBase = File.VariantNum();
		size_t iSel = 0;

		// progress object
		CProgress progress(NumBlock, prog_file, prog_flag);

		// for-loop
		for (int idx=0; idx < NumBlock; idx++)
		{
			switch (VarIdx)
			{
			case 1:  // relative
				INTEGER(R_Index)[0] = idx*bsize + 1; break;
			case 2:  // absolute
				iSel = Selection.NextSelVariant(iSel);
				INTEGER(R_Index)[0] = int(iSel + 1); break;
			}

			// assign sub-selection
			{
				// clear selection
				Sel.ClearSelectVariant();
				// find the first TRUE
				iSel = Selection.NextSelVariant(iSel);
				Sel.varStart = iSel;
				// for-loop
				C_BOOL *pNewSel = Sel.pVariant();
				int bs = bsize;
				for (; bs > 0; bs--)
				{
					iSel = Selection.NextSelVariant(iSel);
					if (iSel < nBase)
					{
						pNewSel[iSel] = TRUE;
						iSel ++;
					} else
						break;
				}
				Sel.varTrueNum = bsize - bs;
				Sel.varEnd = iSel;
			}

			// load data and call the user-defined function
			SEXP call_val = R_NilValue;
			if (num_var > 1)
			{
				for (int i=0; i < num_var; i++)
				{
					SET_ELEMENT(R_call_param, i,
						VarGetData(File, CHAR(STRING_ELT(var_name, i)),
						use_raw_flag, padNA, tolist, rho));
				}
				// call R function
				call_val = Rf_eval(R_fcall, rho);

			} else {
				R_call_param = VarGetData(File, CHAR(STRING_ELT(var_name, 0)),
					use_raw_flag, padNA, tolist, rho);
				// make a call function
				if (VarIdx > 0)
				{
					PROTECT(R_fcall = LCONS(FUN, LCONS(R_Index,
						LCONS(R_call_param, LCONS(R_DotsSymbol, R_NilValue)))));
				} else {
					PROTECT(R_fcall = LCONS(FUN,
						LCONS(R_call_param, LCONS(R_DotsSymbol, R_NilValue))));
				}

				// call R function
				call_val = Rf_eval(R_fcall, rho);
			}

			// store data
			switch (DatType)
			{
			case 1:  // list
				SET_ELEMENT(rv_ans, idx, call_val);
				break;
			case 2:  // connection
				if (OutputConn->text)
				{
					if (Rf_isList(call_val))
					{
						throw ErrSeqArray("the user-defined function should return a character vector.");
					} else if (!Rf_isString(call_val))
					{
						call_val = AS_CHARACTER(call_val);
					}
					size_t n = XLENGTH(call_val);
					for (size_t i=0; i < n; i++)
					{
						ConnPutText(OutputConn, "%s\n", CHAR(STRING_ELT(call_val, i)));
					}
				} else {
					if (TYPEOF(call_val) != RAWSXP)
						throw ErrSeqArray("the user-defined function should return a RAW vector.");
					size_t n = XLENGTH(call_val);
					size_t m = R_WriteConnection(OutputConn, RAW(call_val), n);
					if (n != m)
						throw ErrSeqArray("error in writing to a connection.");
				}
				break;
			case 3:  // gdsn.class
				RAppendGDS(OutputGDS, call_val);
				break;
			}

			// release R_fcall
			if (num_var <= 1) UNPROTECT(1);

			progress.Forward();
		}

		File.Pop_Selection();

		// finally
		UNPROTECT(nProtected);

	COREARRAY_CATCH
}


/// Convert variable-length data to a list
COREARRAY_DLL_EXPORT SEXP SEQ_ListVarData(SEXP len, SEXP val)
{
	const bool is_factor = Rf_isFactor(val) != FALSE;
	size_t d2 = 1;
	SEXP dim = GET_DIM(val);
	if (dim!=R_NilValue && Rf_length(dim)==2)
		d2 = INTEGER(dim)[1];
	SEXP rv_ans = get_list(len, val, d2, is_factor);
	UNPROTECT(1);
	return rv_ans;
}

} // extern "C"
