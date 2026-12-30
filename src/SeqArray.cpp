// ===========================================================
//
// SeqArray.cpp: the C++ codes for the SeqArray package
//
// Copyright (C) 2013-2025    Xiuwen Zheng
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

#include <set>
#include <algorithm>
#include <ctype.h>
#include "Index.h"
#include "ReadByVariant.h"
#include "ReadBySample.h"
#include <Rinternals.h>
#include <R_ext/Rdynload.h>



// ===========================================================
// Library Functions
// ===========================================================

extern "C"
{

static const char *INFO_SEL_NUM_SAMPLE  = "# of selected samples: %s\n";
static const char *INFO_SEL_NUM_VARIANT = "# of selected variants: %s\n";


using namespace SeqArray;

// ===========================================================
// Open a GDS file
// ===========================================================

/// initialize a SeqArray file
COREARRAY_DLL_EXPORT SEXP SEQ_File_Init(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &file = GetFileInfo(gdsfile);
		file.Selection();  // force to initialize selection
	COREARRAY_CATCH
}

/// finalize a SeqArray file
COREARRAY_DLL_EXPORT SEXP SEQ_File_Done(SEXP gdsfile)
{
	COREARRAY_TRY
		int id = Rf_asInteger(RGetListElement(gdsfile, "id"));
		map<int, CFileInfo>::iterator it = GDSFile_ID_Info.find(id);
		if (it != GDSFile_ID_Info.end())
			GDSFile_ID_Info.erase(it);
	COREARRAY_CATCH
}



// ===========================================================
// Set a working space
// ===========================================================

/// push the current filter to the stack and reset the filter
COREARRAY_DLL_EXPORT SEXP SEQ_FilterPushEmpty(SEXP gdsfile)
{
	COREARRAY_TRY
		int id = Rf_asInteger(RGetListElement(gdsfile, "id"));
		map<int, CFileInfo>::iterator it = GDSFile_ID_Info.find(id);
		if (it != GDSFile_ID_Info.end())
		{
			CFileInfo &f = it->second;
			// all samples and variants are selected in the new selection
			f.Push_Selection(false, false);
		} else
			throw ErrSeqArray("The GDS file is closed or invalid.");
	COREARRAY_CATCH
}


/// push the current filter to the stack and not reset the filter
COREARRAY_DLL_EXPORT SEXP SEQ_FilterPushLast(SEXP gdsfile)
{
	COREARRAY_TRY
		int id = Rf_asInteger(RGetListElement(gdsfile, "id"));
		map<int, CFileInfo>::iterator it = GDSFile_ID_Info.find(id);
		if (it != GDSFile_ID_Info.end())
		{
			CFileInfo &f = it->second;
			f.Push_Selection(true, true);
		} else
			throw ErrSeqArray("The GDS file is closed or invalid.");
	COREARRAY_CATCH
}


/// pop up the previous filter from the stack
COREARRAY_DLL_EXPORT SEXP SEQ_FilterPop(SEXP gdsfile)
{
	COREARRAY_TRY
		int id = Rf_asInteger(RGetListElement(gdsfile, "id"));
		map<int, CFileInfo>::iterator it = GDSFile_ID_Info.find(id);
		if (it != GDSFile_ID_Info.end())
		{
			CFileInfo &f = it->second;
			f.Pop_Selection();
		} else
			throw ErrSeqArray("The GDS file is closed or invalid.");
	COREARRAY_CATCH
}


/// insert numeric IDs without NA or NaN, which has no order, and otherwise any
///     ID could be found in the set
static void insert_real_id(set<double> &set_id, SEXP id)
{
	const double *p = REAL(id);
	for (R_xlen_t n=XLENGTH(id); n > 0; n--, p++)
		if (!ISNAN(*p)) set_id.insert(*p);
}

/// set a working space with selected sample id
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceSample(SEXP gdsfile, SEXP samp_id,
	SEXP intersect, SEXP verbose)
{
	int intersect_flag = Rf_asLogical(intersect);

	COREARRAY_TRY

		int nProtected = 0;
		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();
		Sel.ClearStructSample();

		// no need to allocate the selection when all samples are selected
		C_BOOL *pArray = Rf_isNull(samp_id) ? NULL : Sel.pSample();
		int Count = File.SampleNum();
		PdAbstractArray varSamp = File.GetObj("sample.id", TRUE);
		C_SVType sv = GDS_Array_GetSVType(varSamp);
		if (COREARRAY_SV_STRING(sv) && !Rf_isNull(samp_id) && !Rf_isString(samp_id))
		{
			samp_id = PROTECT(AS_CHARACTER(samp_id));
			nProtected ++;
		}

		if (Rf_isInteger(samp_id))
		{
			// initialize
			set<int> set_id;
			set_id.insert(INTEGER(samp_id), INTEGER(samp_id) + XLENGTH(samp_id));
			// sample id
			vector<int> sample_id(Count);
			C_Int32 _st=0, _cnt=Count;
			GDS_Array_ReadData(varSamp, &_st, &_cnt, &sample_id[0], svInt32);

			// set selection
			if (!intersect_flag)
			{
				for (int i=0; i < Count; i++)
					*pArray++ = (set_id.find(sample_id[i]) != set_id.end());
			} else {
				for (int i=0; i < Count; i++, pArray++)
				{
					if (*pArray)
						*pArray = (set_id.find(sample_id[i]) != set_id.end());
				}
			}
		} else if (Rf_isReal(samp_id))
		{
			// initialize
			set<double> set_id;
			insert_real_id(set_id, samp_id);
			// sample id
			vector<double> sample_id(Count);
			C_Int32 _st=0, _cnt=Count;
			GDS_Array_ReadData(varSamp, &_st, &_cnt, &sample_id[0], svFloat64);

			// set selection
			if (!intersect_flag)
			{
				for (int i=0; i < Count; i++)
					*pArray++ = (set_id.find(sample_id[i]) != set_id.end());
			} else {
				for (int i=0; i < Count; i++, pArray++)
				{
					if (*pArray)
						*pArray = (set_id.find(sample_id[i]) != set_id.end());
				}
			}
		} else if (Rf_isString(samp_id))
		{
			// initialize
			set<string> set_id;
			R_xlen_t m = XLENGTH(samp_id);
			for (R_xlen_t i=0; i < m; i++)
				set_id.insert(string(CHAR(STRING_ELT(samp_id, i))));
			// sample id
			vector<string> sample_id(Count);
			C_Int32 _st=0, _cnt=Count;
			GDS_Array_ReadData(varSamp, &_st, &_cnt, &sample_id[0], svStrUTF8);

			// set selection
			if (!intersect_flag)
			{
				for (int i=0; i < Count; i++)
					*pArray++ = (set_id.find(sample_id[i]) != set_id.end());
			} else {
				for (int i=0; i < Count; i++, pArray++)
				{
					if (*pArray)
						*pArray = (set_id.find(sample_id[i]) != set_id.end());
				}
			}
		} else if (Rf_isNull(samp_id))
		{
			Sel.SelectAllSample();
		} else
			throw ErrSeqArray("Invalid type of 'sample.id'.");

		if (Rf_asLogical(verbose) == TRUE)
			Rprintf(INFO_SEL_NUM_SAMPLE, PrettyInt(File.SampleSelNum()));
		if (nProtected > 0) UNPROTECT(nProtected);

	COREARRAY_CATCH
}


/// set a working space with selected samples (logical/raw vector, or index)
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceSample2(SEXP gdsfile, SEXP samp_sel,
	SEXP intersect, SEXP warn, SEXP verbose)
{
	static const char *WARN_SEL_INDEX =
		"rearrange 'sample.sel' to be strictly increasing (and remove duplicates).";
	const int intersect_flag = Rf_asLogical(intersect);
	const int warn_flag = Rf_asLogical(warn);

	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();
		Sel.ClearStructSample();

		// no need to allocate the selection when all samples are selected
		C_BOOL *pArray = Rf_isNull(samp_sel) ? NULL : Sel.pSample();
		int Count = File.SampleNum();

		if (Rf_isLogical(samp_sel) || IS_RAW(samp_sel))
		{
			// a logical vector for selected samples
			if (!intersect_flag)
			{
				if (XLENGTH(samp_sel) != Count)
					throw ErrSeqArray("Invalid length of 'sample.sel'.");
				// set selection
				if (Rf_isLogical(samp_sel))
				{
					int *base = LOGICAL(samp_sel);
					for (int i=0; i < Count; i++)
						*pArray++ = ((*base++) == TRUE);
				} else {
					Rbyte *base = RAW(samp_sel);
					for (int i=0; i < Count; i++)
						*pArray++ = ((*base++) != 0);
				}
			} else {
				if (XLENGTH(samp_sel) != File.SampleSelNum())
				{
					throw ErrSeqArray(
						"Invalid length of 'sample.sel' "
						"(should be equal to the number of selected samples).");
				}
				Sel.ClearStructSample();
				// set selection
				if (Rf_isLogical(samp_sel))
				{
					int *base = LOGICAL(samp_sel);
					for (int i=0; i < Count; i++, pArray++)
					{
						if (*pArray)
							*pArray = ((*base++) == TRUE);
					}
				} else {
					Rbyte *base = RAW(samp_sel);
					for (int i=0; i < Count; i++, pArray++)
					{
						if (*pArray)
							*pArray = ((*base++) != 0);
					}
				}
			}
		} else if (Rf_isInteger(samp_sel) || Rf_isReal(samp_sel))
		{
			if (Rf_isReal(samp_sel))
				samp_sel = AS_INTEGER(samp_sel);

			if (!intersect_flag)
			{
				int *pI = INTEGER(samp_sel);
				R_xlen_t N = XLENGTH(samp_sel);
				// check
				bool if_warn = false;
				int last_I = NA_INTEGER;
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if ((I != NA_INTEGER) && ((I < 1) || (I > Count)))
						throw ErrSeqArray("Out of range 'sample.sel'.");
					if (!if_warn)
					{
						if (I <= last_I) if_warn = true;
						last_I = I;
					}
				}
				if (if_warn && warn_flag) Rf_warning("%s", WARN_SEL_INDEX);
				// set values
				memset((void*)pArray, 0, Count);
				pI = INTEGER(samp_sel);
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if (I != NA_INTEGER) pArray[I-1] = TRUE;
				}
			} else {
				int Cnt = File.SampleSelNum();
				int *pI = INTEGER(samp_sel);
				R_xlen_t N = XLENGTH(samp_sel);
				// check
				bool if_warn = false;
				int last_I = NA_INTEGER;
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if ((I != NA_INTEGER) && ((I < 1) || (I > Cnt)))
						throw ErrSeqArray("Out of range 'sample.sel'.");
					if (!if_warn)
					{
						if (I <= last_I) if_warn = true;
						last_I = I;
					}
				}
				if (if_warn && warn_flag) Rf_warning("%s", WARN_SEL_INDEX);
				// get the current index
				vector<int> Idx;
				Idx.reserve(Cnt);
				for (int i=0; i < Count; i++)
				{
					if (pArray[i]) Idx.push_back(i);
				}
				// set values
				memset((void*)pArray, 0, Count);
				pI = INTEGER(samp_sel);
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if (I != NA_INTEGER) pArray[Idx[I-1]] = TRUE;
				}
			}
		} else if (Rf_isNull(samp_sel))
		{
			Sel.SelectAllSample();
		} else
			throw ErrSeqArray("Invalid type of 'sample.sel'.");

		if (Rf_asLogical(verbose) == TRUE)
			Rprintf(INFO_SEL_NUM_SAMPLE, PrettyInt(File.SampleSelNum()));

	COREARRAY_CATCH
}


} // extern "C"


/// strict weak ordering of IDs
static inline bool id_less(int a, int b) { return a < b; }
static inline bool id_less(double a, double b) { return a < b; }
static inline bool id_less(const char *a, const char *b)
	{ return strcmp(a, b) < 0; }

static inline int id_value(int v) { return v; }
static inline double id_value(double v) { return v; }
static inline const char *id_value(const string &v) { return v.c_str(); }

/// Find the variants with the specified IDs using multiple threads; TID is the
///     type of IDs, and TBUF is the type for reading the GDS node
template<typename TID, typename TBUF> struct COREARRAY_DLL_LOCAL TFindVariantID
{
	typedef typename vector<TID>::const_iterator TIter;

	vector<TID> ids;   ///< the specified IDs, sorted
	C_BOOL *sel;       ///< the selection of variants
	bool intersect;    ///< whether to only search in the selected variants
	C_Int64 nVariant;  ///< the number of variants
	C_Int64 nBlock;    ///< the number of blocks
	int nthread;       ///< the number of threads

	/// the number of variants read each time
	static const C_Int64 SIZE = 16384;

	static inline bool Less(const TID &a, const TID &b) { return id_less(a, b); }

	/// return true if v is found, and q is the last position of the search,
	///     since the IDs in the GDS file are usually in ascending order
	inline bool Find(const TID &v, TIter &q) const
	{
		const TIter end = ids.end();
		if ((q != end) && Less(*q, v))
		{
			// move forward
			ptrdiff_t step = 1;
			while ((end - q > step) && Less(q[step], v)) { q += step; step <<= 1; }
			q = std::lower_bound(q + 1, (end - q > step) ? (q + step) : end, v,
				Less);
		} else if ((q != ids.begin()) && !Less(q[-1], v))
		{
			// move backward
			q = std::lower_bound(ids.begin(), q, v, Less);
		}
		return (q != end) && !Less(v, *q);
	}

	/// called by each thread
	static void ThreadProc(PdAbstractArray node, int i, void *param)
	{
		TFindVariantID &pm = *(TFindVariantID*)param;
		vector<TBUF> buf(SIZE);
		TIter q = pm.ids.begin();
		for (C_Int64 k=pm.nBlock*i/pm.nthread, ke=pm.nBlock*(i+1)/pm.nthread;
			k < ke; k++)
		{
			C_Int32 st = k*SIZE;
			C_Int32 m = (pm.nVariant - st < SIZE) ? (pm.nVariant - st) : SIZE;
			C_BOOL *s = pm.sel + st;
			// skip if there is no selected variant
			if (pm.intersect && (VEC_BOOL_FIND_TRUE(s, s + m) >= s + m)) continue;
			GDS_Array_ReadData(node, &st, &m, &buf[0], TdTraits<TBUF>::SVType);
			for (C_Int32 j=0; j < m; j++)
			{
				if (!pm.intersect || s[j])
					s[j] = pm.Find(id_value(buf[j]), q);
			}
		}
	}

	/// set the selection
	void Run(CFileInfo &File, PdAbstractArray node, bool _intersect,
		int num_thread)
	{
		std::sort(ids.begin(), ids.end(), Less);
		sel = File.Selection().pVariant();
		intersect = _intersect;
		nVariant = File.VariantNum();
		nBlock = (nVariant + SIZE - 1) / SIZE;
		if (num_thread > nBlock) num_thread = nBlock;
		// no R function is called with 'nodes', since an R error does not close
		//     the additional files
		CThreadNodes nodes(node, num_thread);
		nthread = nodes.NumThread();
		nodes.Run(ThreadProc, this);
	}
};


extern "C"
{

/// set a working space with selected variant id
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceVariant(SEXP gdsfile, SEXP var_id,
	SEXP intersect, SEXP verbose, SEXP num_thread)
{
	const bool is_intersect = Rf_asLogical(intersect) != FALSE;
	const int nthread = Rf_asInteger(num_thread);

	COREARRAY_TRY

		int nProtected = 0;
		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();
		Sel.ClearStructVariant();

		PdAbstractArray varVariant = File.GetObj("variant.id", TRUE);
		C_SVType sv = GDS_Array_GetSVType(varVariant);
		if (COREARRAY_SV_STRING(sv) && !Rf_isNull(var_id) && !Rf_isString(var_id))
		{
			var_id = PROTECT(AS_CHARACTER(var_id));
			nProtected ++;
		}

		const R_xlen_t n = Rf_isNull(var_id) ? 0 : XLENGTH(var_id);
		if (Rf_isInteger(var_id))
		{
			TFindVariantID<int, int> pm;
			pm.ids.assign(INTEGER(var_id), INTEGER(var_id) + n);
			pm.Run(File, varVariant, is_intersect, nthread);
		} else if (Rf_isReal(var_id))
		{
			TFindVariantID<double, double> pm;
			pm.ids.reserve(n);
			const double *p = REAL(var_id);
			for (R_xlen_t i=0; i < n; i++)
				if (!ISNAN(p[i])) pm.ids.push_back(p[i]);
			pm.Run(File, varVariant, is_intersect, nthread);
		} else if (Rf_isString(var_id))
		{
			// pointing to the strings in var_id without copying
			TFindVariantID<const char*, string> pm;
			pm.ids.reserve(n);
			for (R_xlen_t i=0; i < n; i++)
				pm.ids.push_back(CHAR(STRING_ELT(var_id, i)));
			pm.Run(File, varVariant, is_intersect, nthread);
		} else if (Rf_isNull(var_id))
		{
			// no need to allocate the selection when all variants are selected
			Sel.SelectAllVariant();
		} else
			throw ErrSeqArray("Invalid type of 'variant.id'.");

		if (Rf_asLogical(verbose) == TRUE)
			Rprintf(INFO_SEL_NUM_VARIANT, PrettyInt(File.VariantSelNum()));
		if (nProtected > 0) UNPROTECT(nProtected);

	COREARRAY_CATCH
}


/// set a working space with selected variants (logical/raw vector, or index)
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceVariant2(SEXP gdsfile, SEXP var_sel,
	SEXP intersect, SEXP warn, SEXP verbose)
{
	static const char *ERR_OUT_RANGE =
		"Out of range 'variant.sel'.";
	static const char *WARN_SEL_INDEX =
		"rearrange 'variant.sel' to be strictly increasing (and remove duplicates).";
	const int intersect_flag = Rf_asLogical(intersect);
	const int warn_flag = Rf_asLogical(warn);

	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();

		// no need to allocate the selection when all variants are selected
		C_BOOL *pArray = Rf_isNull(var_sel) ? NULL : Sel.pVariant();
		int Count = File.VariantNum();

		if (Rf_isLogical(var_sel) || IS_RAW(var_sel))
		{
			// a logical vector for selected samples
			if (!intersect_flag)
			{
				Sel.ClearStructVariant();
				if (XLENGTH(var_sel) != Count)
					throw ErrSeqArray("Invalid length of 'variant.sel'.");
				// set selection
				if (Rf_isLogical(var_sel))
				{
					int *base = LOGICAL(var_sel);
					for (int i=0; i < Count; i++)
						*pArray++ = ((*base++) == TRUE);
				} else {
					Rbyte *base = RAW(var_sel);
					for (int i=0; i < Count; i++)
						*pArray++ = ((*base++) != 0);
				}
			} else {
				Count = XLENGTH(var_sel);
				if (Count != File.VariantSelNum())
				{
					throw ErrSeqArray(
						"Invalid length of 'variant.sel' "
						"(should be equal to the number of selected variants).");
				}
				// call File.SampleSelNum() making varTrueNum, varStart and varEnd available
				// set selection
				pArray += Sel.varStart;
				ssize_t num = 0;
				if (Rf_isLogical(var_sel))
				{
					int *base = LOGICAL(var_sel);
					for (; Count > 0; pArray++)
					{
						if (*pArray)
						{
							Count--;
							if ((*base++) == TRUE) num++; else *pArray = FALSE;
						}
					}
				} else {
					Rbyte *base = RAW(var_sel);
					for (; Count > 0; pArray++)
					{
						if (*pArray)
						{
							Count--;
							if ((*base++) != 0) num++; else *pArray = FALSE;
						}
					}
				}
				// set TSelection structure
				if (num > 0)
				{
					C_BOOL *p = VEC_BOOL_FIND_TRUE(Sel.pVariant() + Sel.varStart,
						Sel.pVariant() + Sel.varEnd);
					Sel.varTrueNum = num;
					Sel.varStart = p - Sel.pVariant();
					for (; num > 0; ) if (*p++) num--;
					Sel.varEnd = p - Sel.pVariant();
				} else {
					Sel.varTrueNum = Sel.varStart = Sel.varEnd = 0;
				}
			}
		} else if (Rf_isInteger(var_sel) || Rf_isReal(var_sel))
		{
			if (Rf_isReal(var_sel))
				var_sel = AS_INTEGER(var_sel);
			if (!intersect_flag)
			{
				R_xlen_t N = XLENGTH(var_sel);
				// check
				if (!vec_i32_bound_check(INTEGER(var_sel), N, Count))
					throw ErrSeqArray(ERR_OUT_RANGE);
				// clear
				Sel.ClearSelectVariant();
				// set values
				bool if_warn = false;
				int last_I = NA_INTEGER;
				ssize_t num=0, st=Count, ed=0;
				int *pI = INTEGER(var_sel);
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if (I != NA_INTEGER)
					{
						if (!pArray[I-1])
						{
							if (!if_warn)
							{
								if (I <= last_I) if_warn = true;
								last_I = I;
							}
							if (I > ed) ed = I;
							ssize_t ii = I - 1;
							if (ii < st) st = ii;
							pArray[ii] = TRUE;
							num ++;
						} else
							if_warn = true;
					}
				}
				if (if_warn && warn_flag) Rf_warning("%s", WARN_SEL_INDEX);
				// set the structure of selected variants
				Sel.varTrueNum = num;
				Sel.varStart = st;
				Sel.varEnd = (ed < st) ? st : ed;
			} else {
				// TODO Optimize ...
				int Cnt = File.VariantSelNum();
				R_xlen_t N = XLENGTH(var_sel);
				// check
				if (!vec_i32_bound_check(INTEGER(var_sel), N, Cnt))
					throw ErrSeqArray(ERR_OUT_RANGE);
				// get the current index
				vector<int> Idx;
				Idx.reserve(Cnt);
				for (int i=0; i < Count; i++)
				{
					if (pArray[i]) Idx.push_back(i);
				}
				// set values
				memset((void*)pArray, 0, Count);
				int *pI = INTEGER(var_sel);
				for (R_xlen_t i=0; i < N; i++)
				{
					int I = *pI ++;
					if (I != NA_INTEGER) pArray[Idx[I-1]] = TRUE;
				}
				Sel.ClearStructVariant();
			}
		} else if (Rf_isNull(var_sel))
		{
			Sel.SelectAllVariant();
			Sel.varStart = 0;
			Sel.varEnd = Sel.varTrueNum = Count;
		} else
			throw ErrSeqArray("Invalid type of 'variant.sel'.");

		if (Rf_asLogical(verbose) == TRUE)
			Rprintf(INFO_SEL_NUM_VARIANT, PrettyInt(File.VariantSelNum()));

	COREARRAY_CATCH
}


inline static SEXP seq_len(size_t n)
{
	SEXP rv_ans = NEW_INTEGER(n);
	int *p = INTEGER(rv_ans);
	for (size_t i=0; i < n; i++) p[i] = i+1;
	return rv_ans;
}

/// get a sorted index according to idx
COREARRAY_DLL_EXPORT SEXP SEQ_GetSortedIndex(SEXP sel, SEXP idx)
{
	const size_t N = XLENGTH(sel);
	SEXP rv_ans = R_NilValue;
	if (Rf_isLogical(sel))
	{
		const int *s = LOGICAL(sel);
		size_t n = 0;
		for (size_t i=0; i < N; i++) if (s[i] == TRUE) n++;
		rv_ans = seq_len(n);
	} else if (IS_RAW(sel))
	{
		const Rbyte *s = RAW(sel);
		size_t n = 0;
		for (size_t i=0; i < N; i++) if (s[i]) n++;
		rv_ans = seq_len(n);
	} else if (Rf_isInteger(sel) || Rf_isNumeric(sel))
	{
		if (Rf_isInteger(sel))
			PROTECT(sel);
		else
			sel = PROTECT(AS_INTEGER(sel));
		const int *s = INTEGER(sel), *I = INTEGER(idx);
		rv_ans = PROTECT(NEW_INTEGER(N));
		int *out = INTEGER(rv_ans);
		int k = 0, last = NA_INTEGER;
		for (size_t i=0; i < N; i++)
		{
			const int j = I[i] - 1, v = s[j];
			if (v != NA_INTEGER)
			{
				if (v != last) { last = v; k++; }
				out[j] = k;
			} else
				out[j] = NA_INTEGER;
		}
		UNPROTECT(2);
	} else {
		Rf_error("Unsupported selection type.");
	}
	return rv_ans;
}



// ================================================================

static bool is_numeric(const string &txt)
{
	char *endptr = (char*)(txt.c_str());
	strtol(txt.c_str(), &endptr, 10);
	return (endptr != txt.c_str()) && (*endptr == 0);
}

/// set a working space flag with selected chromosome(s)
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceChrom(SEXP gdsfile, SEXP include,
	SEXP is_num, SEXP frombp, SEXP tobp, SEXP intersect, SEXP verbose,
	SEXP num_thread)
{
	const int nthread = Rf_asInteger(num_thread);
	int nProtected = 0;
	int *pFrom=NULL, *pTo=NULL;

	int IsNum = Rf_asLogical(is_num);
	int IsIntersect = Rf_asLogical(intersect);
	if (IsIntersect == NA_INTEGER)
		Rf_error("'intersect' should be either FALSE or TRUE.");

	if (Rf_isNull(include))
	{
		if (!Rf_isNull(frombp))
			Rf_error("'from.bp' should be NULL.");
		if (!Rf_isNull(tobp))
			Rf_error("'to.bp' should be NULL.");
	} else {
		include = PROTECT(AS_CHARACTER(include));
		nProtected ++;
		if (!Rf_isNull(frombp) || !Rf_isNull(tobp))
		{
			if (RLength(include) != RLength(frombp))
				Rf_error("'from.bp' should have the same length as 'include'.");
			if (RLength(include) != RLength(tobp))
				Rf_error("'to.bp' should have the same length as 'include'.");
			frombp = PROTECT(AS_INTEGER(frombp));
			tobp = PROTECT(AS_INTEGER(tobp));
			pFrom = INTEGER(frombp); pTo = INTEGER(tobp);
			nProtected += 2;
		}
	}

	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();
		Sel.ClearStructVariant();

		const size_t array_size = File.VariantNum();
		C_BOOL *sel_array = Sel.pVariant();
		vector<C_BOOL> tmp_array;
		if (IsIntersect) tmp_array.resize(array_size);

		C_BOOL *array = IsIntersect ? &tmp_array[0] : sel_array;
		memset(array, FALSE, array_size);

		if (Rf_isNull(include))
		{
			// include = NULL
			if (IsNum == NA_INTEGER)
			{
				memset(array, TRUE, array_size);
			} else {
				CChromIndex &Chrom = File.Chromosome();
				map<string, CChromIndex::TRangeList>::iterator it;
				for (it=Chrom.Map.begin(); it != Chrom.Map.end(); it++)
				{
					bool flag = is_numeric(it->first);
					if (((IsNum==TRUE) && flag) || ((IsNum==FALSE) && !flag))
					{
						CChromIndex::TRangeList &rng = it->second;
						vector<CChromIndex::TRange>::iterator it;
						for (it=rng.begin(); it != rng.end(); it++)
						{
							memset(&array[it->Start], TRUE, it->Length);
						}
					}
				}
			}

		} else {
			// include != NULL
			// with from.bp and to.bp, the positions are read from the GDS node
			//     via a cache, instead of loading the positions of all variants
			CPositionCache *PosCache = NULL;
			if (pFrom && pTo)
				PosCache = &File.PositionCache();

			CChromIndex &Chrom = File.Chromosome();
			map<string, CRangeSet> RngSets;  // Chromosome ==> CRangeSet

			R_xlen_t n = XLENGTH(include);
			for (R_xlen_t idx=0; idx < n; idx++)
			{
				string s = CHAR(STRING_ELT(include, idx));
				if (IsNum == TRUE)
				{
					if (!is_numeric(s)) continue;
				} else if (IsNum == FALSE)
				{
					if (is_numeric(s)) continue;
				}

				map<string, CChromIndex::TRangeList>::iterator it =
					Chrom.Map.find(s);
				if (it != Chrom.Map.end())
				{
					if (PosCache)
					{
						// if specify from.bp and to.bp
						int from = pFrom[idx], to = pTo[idx];
						if (from == NA_INTEGER) from = 0;
						if (to == NA_INTEGER) to = 2147483647;
						RngSets[s].AddRange(from, to);
					} else {
						// no from.bp and to.bp
						CChromIndex::TRangeList &rng = it->second;
						vector<CChromIndex::TRange>::iterator p;
						for (p=rng.begin(); p != rng.end(); p++)
						{
							memset(&array[p->Start], TRUE, p->Length);
						}
					}
				}
			}

			if (PosCache)
			{
				// Chromosome ==> CRangeSet
				map<string, CRangeSet>::iterator it;
				for (it=RngSets.begin(); it != RngSets.end(); it++)
				{
					CChromIndex::TRangeList &rng = Chrom.Map[it->first];
					const C_BOOL *sel = IsIntersect ? sel_array : NULL;
					if (nthread > 1)
					{
						PosCache->FindInRangeThread(rng, it->second, sel, array,
							nthread);
					} else {
						vector<CChromIndex::TRange>::const_iterator p;
						for (p=rng.begin(); p != rng.end(); p++)
						{
							PosCache->FindInRange(p->Start, p->Start + p->Length,
								it->second, sel, array);
						}
					}
				}
			}
		}

		if (IsIntersect)
		{
			// TODO: optimized by SIMD
			C_BOOL *p = sel_array, *s = array;
			for (size_t n=array_size; n > 0; n--)
				(*p++) &= (*s++);
		}
		if (Rf_asLogical(verbose) == TRUE)
			Rprintf(INFO_SEL_NUM_VARIANT, PrettyInt(File.VariantSelNum()));

		UNPROTECT(nProtected);

	COREARRAY_CATCH
}


// ================================================================

inline static bool str_less(const char *a, const char *b)
	{ return strcmp(a, b) < 0; }

} // extern "C"


/// Find the variants in annotation/id using multiple threads
struct COREARRAY_DLL_LOCAL TFindAnnotID
{
	typedef vector<const char*>::const_iterator TIter;

	vector<const char*> ids;  ///< the specified IDs, sorted
	C_BOOL *sel;       ///< the output, the selection of variants
	C_Int64 nVariant;  ///< the number of variants
	C_Int64 nBlock;    ///< the number of blocks
	int nthread;       ///< the number of threads
	bool ret_idx;      ///< whether to get the index of the first match
	/// the number of matched variants in each thread, if ret_idx
	vector<C_Int64> num;
	/// the index of the first match (starting from 1) among the matched variants
	///     in the thread, for each of the sorted IDs (0 for no match)
	vector< vector<C_Int32> > first;

	/// the number of variants read each time
	static const C_Int64 SIZE = 4096;

	/// called by each thread
	static void ThreadProc(PdAbstractArray node, int i, void *param)
	{
		TFindAnnotID &pm = *(TFindAnnotID*)param;
		const TIter it_st = pm.ids.begin(), it_ed = pm.ids.end();
		vector<string> buf(SIZE);
		C_Int64 n = 0;
		if (pm.ret_idx) pm.first[i].resize(pm.ids.size(), 0);
		for (C_Int64 k=pm.nBlock*i/pm.nthread, ke=pm.nBlock*(i+1)/pm.nthread;
			k < ke; k++)
		{
			C_Int32 st = k*SIZE;
			C_Int32 m = (pm.nVariant - st < SIZE) ? (pm.nVariant - st) : SIZE;
			C_BOOL *p = pm.sel + st;
			GDS_Array_ReadData(node, &st, &m, &buf[0], svStrUTF8);
			for (C_Int32 j=0; j < m; j++)
			{
				const char *s = buf[j].c_str();
				TIter it = lower_bound(it_st, it_ed, s, str_less);
				const bool found = (it != it_ed) && !str_less(s, *it);
				p[j] = found;
				if (found && pm.ret_idx)
				{
					n ++;
					C_Int32 &v = pm.first[i][it - it_st];
					if (v == 0) v = n;
				}
			}
		}
		pm.num[i] = n;
	}
};


extern "C"
{

/// set a working space flag with selected annotation id
COREARRAY_DLL_EXPORT SEXP SEQ_SetSpaceAnnotID(SEXP gdsfile, SEXP ID, SEXP RetIdx,
	SEXP Verbose, SEXP num_thread)
{
	static const char *ERR_DIM = "Invalid dimension of '%s'.";
	static const char *VarName = "annotation/id";

	// ret.idx=NA is treated as FALSE
	const bool ret_idx = (Rf_asLogical(RetIdx) == TRUE);
	int verbose = Rf_asLogical(Verbose);
	if (verbose == NA_LOGICAL)
		Rf_error("'verbose' must be TRUE or FALSE.");

	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);

		// check
		PdAbstractArray N = File.GetObj(VarName, TRUE);
		int ndim = GDS_Array_DimCnt(N);
		if (ndim != 1)
			throw ErrSeqArray(ERR_DIM, VarName);
		C_Int32 len;
		GDS_Array_GetDim(N, &len, 1);
		if (len != File.VariantNum())
			throw ErrSeqArray(ERR_DIM, VarName);

		TSelection &Sel = File.Selection();
		// sorted IDs, pointing to the strings in ID without copying
		TFindAnnotID pm;
		vector<const char*> &id_lst = pm.ids;
		const size_t n = XLENGTH(ID);
		id_lst.reserve(n);
		for (size_t i=0; i < n; i++)
		{
			SEXP s = STRING_ELT(ID, i);
			if (s == NA_STRING) continue;
			const char *p = CHAR(s);
			// skip missing IDs: "" or "."
			if ((p[0] != 0) && !(p[0] == '.' && p[1] == 0))
				id_lst.push_back(p);
		}
		sort(id_lst.begin(), id_lst.end(), str_less);

		// find the IDs
		pm.sel = Sel.pVariant();
		pm.nVariant = len;
		pm.nBlock = (pm.nVariant + pm.SIZE - 1) / pm.SIZE;
		pm.ret_idx = ret_idx;
		Sel.varTrueNum = -1;
		{
			// no R function is called with 'nodes', since an R error does not
			//     close the additional files
			int nthread = Rf_asInteger(num_thread);
			if (nthread > pm.nBlock) nthread = pm.nBlock;
			CThreadNodes nodes(N, nthread);
			pm.nthread = nodes.NumThread();
			pm.num.resize(pm.nthread);
			pm.first.resize(pm.nthread);
			nodes.Run(TFindAnnotID::ThreadProc, &pm);
		}

		if (verbose)
			Rprintf(INFO_SEL_NUM_VARIANT, PrettyInt(File.VariantSelNum()));

		// output, the same as match(ID, seqGetData(, "annotation/id"))
		if (ret_idx)
		{
			PROTECT(rv_ans = NEW_INTEGER(n));
			int *pv = INTEGER(rv_ans);
			const TFindAnnotID::TIter it_st = id_lst.begin(), it_ed = id_lst.end();
			for (size_t i=0; i < n; i++)
			{
				SEXP s = STRING_ELT(ID, i);
				pv[i] = NA_INTEGER;
				if (s == NA_STRING) continue;
				const char *ss = CHAR(s);
				TFindAnnotID::TIter it = lower_bound(it_st, it_ed, ss, str_less);
				if ((it != it_ed) && !str_less(ss, *it))
				{
					// the first thread with a match
					C_Int64 start = 0;
					for (int j=0; j < pm.nthread; j++)
					{
						const C_Int32 v = pm.first[j][it - it_st];
						if (v > 0) { pv[i] = start + v; break; }
						start += pm.num[j];
					}
				}
			}
			UNPROTECT(1);
		}

	COREARRAY_CATCH
}


// ================================================================

/// get a working space flag with selected samples and variants
COREARRAY_DLL_EXPORT SEXP SEQ_GetSpace(SEXP gdsfile, SEXP UseRaw)
{
	int use_raw_flag = Rf_asLogical(UseRaw);
	if (use_raw_flag == NA_LOGICAL)
		Rf_error("'.useraw' must be TRUE or FALSE.");

	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &Sel = File.Selection();

		// output
		PROTECT(rv_ans = NEW_LIST(2));
		SEXP tmp;

		// sample selection
		size_t n = File.SampleNum();
		if (use_raw_flag)
		{
			PROTECT(tmp = NEW_RAW(n));
			memcpy(RAW(tmp), Sel.pSample(), n);
		} else {
			PROTECT(tmp = NEW_LOGICAL(n));
			int *p = LOGICAL(tmp);
			C_BOOL *s = Sel.pSample();
			for (; n > 0; n--) *p++ = *s++;
		}
		SET_ELEMENT(rv_ans, 0, tmp);

		// variant selection
		n = File.VariantNum();
		if (use_raw_flag)
		{
			PROTECT(tmp = NEW_RAW(n));
			memcpy(RAW(tmp), Sel.pVariant(), n);
		} else {
			PROTECT(tmp = NEW_LOGICAL(n));
			int *p = LOGICAL(tmp);
			C_BOOL *s = Sel.pVariant();
			for (; n > 0; n--) *p++ = *s++;
		}
		SET_ELEMENT(rv_ans, 1, tmp);

		PROTECT(tmp = NEW_CHARACTER(2));
			SET_STRING_ELT(tmp, 0, Rf_mkChar("sample.sel"));
			SET_STRING_ELT(tmp, 1, Rf_mkChar("variant.sel"));
		SET_NAMES(rv_ans, tmp);

		UNPROTECT(4);

	COREARRAY_CATCH
}

/// get a raw vector for selected samples
COREARRAY_DLL_EXPORT SEXP SEQ_GetSpaceSample(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		size_t n = File.SampleNum();  // # of samples
		// output
		PROTECT(rv_ans = NEW_RAW(n));
		TSelection &Sel = File.Selection();
		memcpy(RAW(rv_ans), Sel.pSample(), n);
		UNPROTECT(1);
	COREARRAY_CATCH
}

/// get a raw vector for selected variants
COREARRAY_DLL_EXPORT SEXP SEQ_GetSpaceVariant(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		size_t n = File.VariantNum();  // # of variants
		// output
		PROTECT(rv_ans = NEW_RAW(n));
		TSelection &Sel = File.Selection();
		memcpy(RAW(rv_ans), Sel.pVariant(), n);
		UNPROTECT(1);
	COREARRAY_CATCH
}


// ===========================================================

inline static C_BOOL *CLEAR_SELECTION(size_t num, C_BOOL *p)
{
	while (num > 0)
	{
		if (*p != FALSE) { num--; *p = FALSE; }
		p ++;
	}
	return p;
}
inline static C_BOOL *SKIP_SELECTION(size_t num, C_BOOL *p)
{
	while (num > 0)
	{
		if (*p != FALSE) num--;
		p ++;
	}
	return p;
}


/// split the selected variants according to multiple processes
COREARRAY_DLL_EXPORT SEXP SEQ_SplitSelection(SEXP gdsfile, SEXP split,
	SEXP index, SEXP n_process, SEXP selection_flag)
{
	const char *split_str = CHAR(STRING_ELT(split, 0));
	int Process_Index = Rf_asInteger(index) - 1;  // starting from 0
	int Num_Process = Rf_asInteger(n_process);
	int SelFlag = Rf_asLogical(selection_flag);

	COREARRAY_TRY

		// selection object
		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &s = File.Selection();

		// the total number of selected elements
		int SelectCount;
		C_BOOL *sel;
		if (strcmp(split_str, "by.variant") == 0)
		{
			sel = s.pVariant();
			SelectCount = File.VariantSelNum();
			s.ClearStructVariant();
		} else if (strcmp(split_str, "by.sample") == 0)
		{
			sel = s.pSample();
			SelectCount = File.SampleSelNum();
			s.ClearStructSample();
		} else {
			return rv_ans;
		}

		// split a list
		vector<int> split(Num_Process);
		double avg = (double)SelectCount / Num_Process;
		double start = 0;
		for (int i=0; i < Num_Process; i++)
		{
			start += avg;
			split[i] = (int)(start + 0.5);
		}

		// ---------------------------------------------------
		int st = 0;
		for (int i=0; i < Process_Index; i++)
		{
			sel = CLEAR_SELECTION(split[i] - st, sel);
			st = split[i];
		}
		int ans_n = split[Process_Index] - st;
		sel = SKIP_SELECTION(ans_n, sel);
		st = split[Process_Index];
		for (int i=Process_Index+1; i < Num_Process; i++)
		{
			sel = CLEAR_SELECTION(split[i] - st, sel);
			st = split[i];
		}

		// ---------------------------------------------------
		// output
		if (SelFlag == TRUE)
		{
			rv_ans = NEW_LOGICAL(SelectCount);
			int *p = INTEGER(rv_ans);
			memset((void*)p, 0, sizeof(int) * size_t(SelectCount));
			if (Process_Index > 0)
				p += split[Process_Index-1];
			for (; ans_n > 0; ans_n--) *p++ = TRUE;
		} else {
			rv_ans = Rf_ScalarInteger(ans_n);
		}

	COREARRAY_CATCH
}


/// split the selected variants according to multiple processes
COREARRAY_DLL_EXPORT SEXP SEQ_SplitSelectionX(SEXP gdsfile, SEXP index,
	SEXP split, SEXP sel_idx, SEXP sel_variant, SEXP sel_sample, SEXP bl_size,
	SEXP selection_flag, SEXP totlen)
{
	int job_idx = Rf_asInteger(index) - 1;  // starting from 0
	const bool split_by_variant = Rf_asLogical(split)==TRUE;
	const bool sel_flag = Rf_asLogical(selection_flag)==TRUE;
	const int *p_sel_idx = INTEGER(sel_idx);
	const int blsize = Rf_asInteger(bl_size);
	const int tlen = Rf_asInteger(totlen);

	COREARRAY_TRY

		// selection object
		CFileInfo &File = GetFileInfo(gdsfile);
		TSelection &s = File.Selection();

		// clear and initialize
		int ntot;
		C_BOOL *base_sel, *p_sel;
		if (split_by_variant)
		{
			ntot = File.VariantNum();
			base_sel = (C_BOOL*)RAW(sel_variant);
			p_sel = s.pVariant();
			s.ClearSelectVariant();
		} else {
			ntot = File.SampleNum();
			base_sel = (C_BOOL*)RAW(sel_sample);
			p_sel = s.pSample();
			memset(p_sel, 0, ntot);
		}

		// set selection
		const int st = p_sel_idx[job_idx] - 1;
		int n = 0, i = st;
		for (; n<blsize && i<ntot; i++)
		{
			if (base_sel[i])
				{ p_sel[i] = TRUE; n++; }
		}

		// finalize
		if (split_by_variant)
		{
			s.varTrueNum = n;
			s.varStart = st; s.varEnd = i;
		} else {
			s.ClearStructSample();
		}

		// ---------------------------------------------------
		// output
		if (sel_flag)
		{
			rv_ans = NEW_LOGICAL(tlen);
			int *p = INTEGER(rv_ans);
			memset((void*)p, 0, sizeof(int) * size_t(tlen));
			p += blsize * job_idx;
			for (; n > 0; n--) *p++ = TRUE;
		} else {
			rv_ans = Rf_ScalarInteger(n);
		}

	COREARRAY_CATCH
}


/// set a working space with selected variant id
COREARRAY_DLL_EXPORT SEXP SEQ_Summary(SEXP gdsfile, SEXP varname)
{
	COREARRAY_TRY

		// the selection
		CFileInfo &File = GetFileInfo(gdsfile);
		// the GDS root node
		PdGDSFolder Root = GDS_R_SEXP2FileRoot(gdsfile);
		// the variable name
		string vn = CHAR(STRING_ELT(varname, 0));

		if ((vn=="genotype") || (vn=="phase"))
		{
			PdGDSObj vGeno = GDS_Node_Path(Root, "genotype/data", FALSE);
			if (vGeno == NULL)
			{
				vGeno = GDS_Node_Path(Root, "genotype/~data", FALSE);
			}

			PROTECT(rv_ans = NEW_LIST(2));

				SEXP I32 = PROTECT(NEW_INTEGER(3));
				SET_ELEMENT(rv_ans, 0, I32);
				C_Int32 Buf[4];
				if (vGeno)
					GDS_Array_GetDim(vGeno, Buf, 3);
				else
					Buf[2] = NA_INTEGER;
				INTEGER(I32)[0] = Buf[2];
				INTEGER(I32)[1] = File.SampleNum();
				INTEGER(I32)[2] = File.VariantNum();

				SEXP S32 = PROTECT(NEW_INTEGER(3));
				SET_ELEMENT(rv_ans, 1, S32);
				INTEGER(S32)[0] = Buf[2];
				INTEGER(S32)[1] = File.SampleSelNum();
				INTEGER(S32)[2] = File.VariantSelNum();

			SEXP tmp = PROTECT(NEW_CHARACTER(2));
				SET_STRING_ELT(tmp, 0, Rf_mkChar("dim"));
				SET_STRING_ELT(tmp, 1, Rf_mkChar("seldim"));
				SET_NAMES(rv_ans, tmp);
			UNPROTECT(4);

		} else {
			PdGDSObj var = GDS_Node_Path(Root, vn.c_str(), TRUE);
			rv_ans = Rf_ScalarInteger(GDS_Array_GetTotalCount(var));
		}

	COREARRAY_CATCH
}


/// numeric chromosome codes in ascending order, followed by the others
static bool chrom_less(const pair<string, int> &a, const pair<string, int> &b)
{
	bool na = is_numeric(a.first), nb = is_numeric(b.first);
	if (na && nb)
	{
		return strtol(a.first.c_str(), NULL, 10) <
			strtol(b.first.c_str(), NULL, 10);
	}
	return na && !nb;
}

/// get the number of selected variants per chromosome, using the
///     run-length encoding of chromosome instead of reading 'chromosome'
COREARRAY_DLL_EXPORT SEXP SEQ_SummaryChrom(SEXP gdsfile)
{
	COREARRAY_TRY

		CFileInfo &File = GetFileInfo(gdsfile);
		CChromIndex &Chrom = File.Chromosome();
		const vector<string> &rle_val = Chrom.RLE_Values();
		const vector<C_UInt32> &rle_len = Chrom.RLE_Lengths();
		const bool sel_all = (File.VariantSelNum() == File.VariantNum());

		// a chromosome may have several runs if 'chromosome' is not sorted
		map<string, int> cnt;
		if (sel_all)
		{
			for (size_t i=0; i < rle_val.size(); i++)
				cnt[rle_val[i]] += rle_len[i];
		} else {
			TSelection &Sel = File.Selection();
			ssize_t st = 0;
			for (size_t i=0; i < rle_val.size(); i++)
			{
				// only count within [varStart, varEnd)
				ssize_t s = std::max(st, Sel.varStart);
				ssize_t e = std::min(st + (ssize_t)rle_len[i], Sel.varEnd);
				if (s < e)
				{
					size_t n = GetNumOfTRUE(Sel.pVariant() + s, e - s);
					if (n > 0) cnt[rle_val[i]] += n;
				}
				st += rle_len[i];
			}
		}

		// sort, and the non-numeric codes stay in the byte order of map
		vector< pair<string, int> > lst(cnt.begin(), cnt.end());
		std::stable_sort(lst.begin(), lst.end(), chrom_less);

		// output a named integer vector
		const size_t n = lst.size();
		rv_ans = PROTECT(NEW_INTEGER(n));
		SEXP nm = PROTECT(NEW_CHARACTER(n));
		for (size_t k=0; k < n; k++)
		{
			INTEGER(rv_ans)[k] = lst[k].second;
			const string &s = lst[k].first;
			SET_STRING_ELT(nm, k, Rf_mkCharLen(s.c_str(), s.size()));
		}
		SET_NAMES(rv_ans, nm);
		UNPROTECT(2);

	COREARRAY_CATCH
}


/// get a logical vector with selection
COREARRAY_DLL_EXPORT SEXP SEQ_SelectFlag(SEXP select, SEXP len)
{
	R_len_t n = XLENGTH(select);
	if (XLENGTH(len) != n)
		Rf_error("Index variable Rf_error.");

	int *p = INTEGER(len);
	R_len_t m = 0;
	for (R_len_t k=n; k > 0; k--, p++)
	{
		if (*p > 0) m += *p;
	}

	SEXP rv_ans = NEW_LOGICAL(m);
	int *r = INTEGER(rv_ans), *s = INTEGER(select);
	p = INTEGER(len);
	for (; n > 0; n--, s++, p++)
	{
		for (int k=*p; k > 0; k--)
			*r++ = *s;
	}

	return rv_ans;
}


/// require reloading chromosom coding
COREARRAY_DLL_EXPORT SEXP SEQ_ResetChrom(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		File.ResetChromosome();
	COREARRAY_CATCH
}

/// find the variants on a chromosome with a position in 'pos' (in ascending
///     order without NA), only the variants in the current filter if
///     intersect=TRUE; the positions are read piece by piece. Return a list of
///     the positions and the variant indices (starting from 1) in file order.
///     The positions are read with multiple threads if num_thread > 1
COREARRAY_DLL_EXPORT SEXP SEQ_FindPosition(SEXP gdsfile, SEXP chrom, SEXP pos,
	SEXP intersect, SEXP num_thread)
{
	const int nthread = Rf_asInteger(num_thread);
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		const C_BOOL *sel = NULL;
		if (Rf_asLogical(intersect) == TRUE)
			sel = File.Selection().pVariant();
		// the output of each thread
		vector< vector<int> > idx(1), bp(1);
		CChromIndex &Chrom = File.Chromosome();
		map<string, CChromIndex::TRangeList>::iterator it =
			Chrom.Map.find(CHAR(STRING_ELT(chrom, 0)));
		if ((it != Chrom.Map.end()) && (XLENGTH(pos) > 0))
		{
			CPositionCache &Cache = File.PositionCache();
			if (nthread > 1)
			{
				Cache.FindMatchThread(it->second, INTEGER(pos), XLENGTH(pos),
					sel, nthread, idx, bp);
			} else {
				vector<CChromIndex::TRange>::const_iterator p;
				for (p=it->second.begin(); p != it->second.end(); p++)
				{
					Cache.FindMatch(p->Start, p->Start + p->Length, INTEGER(pos),
						XLENGTH(pos), sel, idx[0], bp[0]);
				}
			}
		}
		size_t n = 0;
		for (size_t i=0; i < idx.size(); i++) n += idx[i].size();
		rv_ans = PROTECT(NEW_LIST(2));
		for (int k=0; k < 2; k++)
		{
			vector< vector<int> > &src = (k == 0) ? bp : idx;
			SEXP v = NEW_INTEGER(n);
			SET_ELEMENT(rv_ans, k, v);
			int *s = INTEGER(v);
			for (size_t i=0; i < src.size(); i++)
			{
				if (src[i].empty()) continue;
				memcpy(s, &src[i][0], sizeof(int)*src[i].size());
				s += src[i].size();
				vector<int>().swap(src[i]);
			}
		}
		UNPROTECT(1);
	COREARRAY_CATCH
}

/// clear the cached positions when 'position' is changed
COREARRAY_DLL_EXPORT SEXP SEQ_ResetPosition(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		File.ResetPosition();
	COREARRAY_CATCH
}



// ===========================================================
// Initialize the process variables
// ===========================================================

COREARRAY_DLL_EXPORT SEXP SEQ_SetProcess(SEXP proc_idx, SEXP proc_cnt,
	SEXP status_fname)
{
	// process_index
	if (!Rf_isNull(proc_idx))
		*R_Process_Index = Rf_asInteger(proc_idx);
	// process_count
	if (!Rf_isNull(proc_cnt))
		*R_Process_Count = Rf_asInteger(proc_cnt);
	// process_status_fname
	if (!Rf_isNull(status_fname))
	{
		R_Process_StatusFName.clear();
		if (Rf_isString(status_fname))
		{
			const int n = Rf_length(status_fname);
			R_Process_StatusFName.resize(n);
			for (int i=0; i < n; i++)
			{
				SEXP s = STRING_ELT(status_fname, i);
				R_Process_StatusFName[i] = Rf_translateChar(s);
			}
		}
	}
	// return
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_SetProcessBlock(SEXP blk_idx, SEXP blk_cnt)
{
	// block_index
	if (!Rf_isNull(blk_idx))
	{
		R_Block_Index = Rf_asInteger(blk_idx);
		if (R_Process_Block_Index)
			*R_Process_Block_Index = R_Block_Index;
	}
	// block_count
	if (!Rf_isNull(blk_cnt))
	{
		R_Block_Count = Rf_asInteger(blk_cnt);
		if (R_Process_Block_Count)
			*R_Process_Block_Count = R_Block_Count;
	}
	// return
	return R_NilValue;
}



// ===========================================================
// Get system configuration
// ===========================================================

COREARRAY_DLL_EXPORT SEXP SEQ_AppendFill(SEXP gdsnode, SEXP val, SEXP cnt)
{
	COREARRAY_TRY
		PdGDSObj obj = GDS_R_SEXP2Obj(gdsnode, FALSE);
		C_Int64 n = (C_Int64)Rf_asReal(cnt);
		const ssize_t SIZE = 65536;
		switch(TYPEOF(val))
		{
		case RAWSXP:
			{
				vector<C_Int8> buf(SIZE, C_Int8(RAW(val)[0]));
				for (ssize_t m; n > 0; n -= m)
				{
					m = (n <= SIZE) ? n : SIZE;
					GDS_Array_AppendData(obj, m, &buf[0], svInt8);
				}
				break;
			}
		case INTSXP:
			{
				vector<C_Int32> buf(SIZE, Rf_asInteger(val));
				for (ssize_t m; n > 0; n -= m)
				{
					m = (n <= SIZE) ? n : SIZE;
					GDS_Array_AppendData(obj, m, &buf[0], svInt32);
				}
				break;
			}
		case REALSXP:
			{
				vector<double> buf(SIZE, Rf_asReal(val));
				for (ssize_t m; n > 0; n -= m)
				{
					m = (n <= SIZE) ? n : SIZE;
					GDS_Array_AppendData(obj, m, &buf[0], svFloat64);
				}
				break;
			}
		default:
			throw ErrSeqArray(
				"Invalid type of 'elm', it should be raw, int or real");
		}
	COREARRAY_CATCH
}



// ===========================================================
// Clear VarMap in a GDS file
// ===========================================================

COREARRAY_DLL_EXPORT SEXP SEQ_ClearVarMap(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		File.VarMap().clear();
	COREARRAY_CATCH
}

/// Clear the variables in VarMap which use the GDS nodes given by their paths
///     (with the cached indexing), before the nodes are unloaded
COREARRAY_DLL_EXPORT SEXP SEQ_ClearVarMapNode(SEXP gdsfile, SEXP path)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		map<string, TVarMap> &VarMap = File.VarMap();
		for (R_xlen_t i=0; i < XLENGTH(path); i++)
		{
			const string s(CHAR(STRING_ELT(path, i)));
			// TVarMap::Name is the path of the GDS node used by the variable
			map<string, TVarMap>::iterator it = VarMap.begin();
			while (it != VarMap.end())
			{
				if (it->second.Name == s)
					VarMap.erase(it++);
				else
					it++;
			}
			// the positions cached in a sliding window
			if (s == "position") File.ResetPosition();
		}
	COREARRAY_CATCH
}


// ===========================================================
// Get system configuration
// ===========================================================

/// the number of alleles per site
COREARRAY_DLL_EXPORT SEXP SEQ_System()
{
	COREARRAY_TRY

		int nProtect = 0;
		rv_ans = PROTECT(NEW_LIST(3));
		SEXP nm = PROTECT(NEW_CHARACTER(3));
		nProtect += 2;
		SET_NAMES(rv_ans, nm);

		// the number of logical cores
		SET_ELEMENT(rv_ans, 0, Rf_ScalarInteger(GDS_Mach_GetNumOfCores()));
		SET_STRING_ELT(nm, 0, Rf_mkChar("num.logical.core"));

		// compiler
		SEXP Compiler = PROTECT(NEW_CHARACTER(2));
		nProtect ++;
		SET_ELEMENT(rv_ans, 1, Compiler);
		SET_STRING_ELT(nm, 1, Rf_mkChar("compiler"));
	#ifdef __VERSION__
		SET_STRING_ELT(Compiler, 0, Rf_mkChar(__VERSION__));
	#endif
	#ifdef __GNUC__
		char buf_compiler[128] = { 0 };
		#ifndef __GNUC_PATCHLEVEL__
		#   define __GNUC_PATCHLEVEL__    0
		#endif
		snprintf(buf_compiler, sizeof(buf_compiler), "GNUG_v%d.%d.%d",
			__GNUC__, __GNUC_MINOR__, __GNUC_PATCHLEVEL__);
		SET_STRING_ELT(Compiler, 1, Rf_mkChar(buf_compiler));
	#endif

		// compiler flags
		vector<string> ss;
	#ifdef COREARRAY_SIMD_SSE
		ss.push_back("SSE");
	#endif
	#ifdef COREARRAY_SIMD_SSE2
		ss.push_back("SSE2");
	#endif
	#ifdef COREARRAY_SIMD_SSE3
		ss.push_back("SSE3");
	#endif
	#ifdef COREARRAY_SIMD_SSSE3
		ss.push_back("SSSE3");
	#endif
	#ifdef COREARRAY_SIMD_SSE4_1
		ss.push_back("SSE4.1");
	#endif
	#ifdef COREARRAY_SIMD_SSE4_2
		ss.push_back("SSE4.2");
	#endif
	#ifdef COREARRAY_SIMD_AVX
		ss.push_back("AVX");
	#endif
	#ifdef COREARRAY_SIMD_AVX2
		ss.push_back("AVX2");
	#endif
	#ifdef COREARRAY_SIMD_AVX512F
		ss.push_back("AVX512F");
	#endif
	#ifdef COREARRAY_SIMD_AVX512BW
		ss.push_back("AVX512BW");
	#endif
	#ifdef COREARRAY_SIMD_AVX512CD
		ss.push_back("AVX512CD");
	#endif
	#ifdef COREARRAY_SIMD_AVX512DQ
		ss.push_back("AVX512DQ");
	#endif
	#ifdef COREARRAY_SIMD_AVX512VL
		ss.push_back("AVX512VL");
	#endif
	#ifdef COREARRAY_SIMD_FMA
		ss.push_back("FMA");
	#endif
	#ifdef COREARRAY_SIMD_FMA4
		ss.push_back("FMA4");
	#endif
	#ifdef COREARRAY_POPCNT
		ss.push_back("POPCNT");
	#endif
		SEXP SIMD = PROTECT(NEW_CHARACTER(ss.size()));
		nProtect ++;
		SET_ELEMENT(rv_ans, 2, SIMD);
		SET_STRING_ELT(nm, 2, Rf_mkChar("compiler.flag"));
		for (int i=0; i < (int)ss.size(); i++)
			SET_STRING_ELT(SIMD, i, Rf_mkChar(ss[i].c_str()));

		UNPROTECT(nProtect);

	COREARRAY_CATCH
}



// ===========================================================
// Debug information
// ===========================================================

/// the number of alleles per site
COREARRAY_DLL_EXPORT SEXP SEQ_Debug(SEXP gdsfile)
{
	COREARRAY_TRY
		CFileInfo &File = GetFileInfo(gdsfile);
		int ploidy = File.Ploidy();
		TSelection &Sel = File.Selection();

		Rprintf("Selected samples:\n");
		TSelection::TSampStruct *p = Sel.GetStructSample();
		while (p->length > 0)
		{
			Rprintf("    start: %d, length: %d, sel: %p\n",
				int(p->offset/ploidy), int(p->length/ploidy), p->sel);
			p++;
		}

		Rprintf("Selected variants:\n");
		Sel.GetStructVariant();
		Rprintf("    start: %d, end: %d, num: %d\n", (int)Sel.varStart,
			(int)Sel.varEnd, (int)Sel.varTrueNum);

		return R_NilValue;
	COREARRAY_CATCH
}



// ===========================================================
// Progress object
// ===========================================================

static void free_progress(SEXP ref)
{
    CProgress *obj = (CProgress*)R_ExternalPtrAddr(ref);
    if (obj) delete obj;
}

/// Get a progress bar object
COREARRAY_DLL_EXPORT SEXP SEQ_Progress(SEXP Count, SEXP NProc)
{
	C_Int64 TotalCount = (C_Int64)Rf_asReal(Count);
	if (TotalCount < 0)
		Rf_error(".seqProgress(): the total number should be >= 0.");
	int nproc = Rf_asInteger(NProc);
	if (nproc <= 0)
		Rf_error(".seqProgress(): the number of processes should be > 0.");
	COREARRAY_TRY
		CProgress *obj = new CProgress(TotalCount, NULL, true);
		rv_ans = PROTECT(R_MakeExternalPtr(obj, R_NilValue, R_NilValue));
		R_RegisterCFinalizerEx(rv_ans, free_progress, TRUE);
		Rf_setAttrib(rv_ans, R_ClassSymbol, Rf_mkString("SeqClass_Progress"));
		UNPROTECT(1);
	COREARRAY_CATCH
}

/// Get a progress bar object
COREARRAY_DLL_EXPORT SEXP SEQ_ProgressAdd(SEXP ref, SEXP inc)
{
	if (Rf_isNull(ref)) return R_NilValue;
	if (!Rf_inherits(ref, "SeqClass_Progress"))
		Rf_error("the object should be created by .seqProgress()");
	C_Int64 v = (C_Int64)Rf_asReal(inc);
	COREARRAY_TRY
		CProgress *obj = (CProgress*)R_ExternalPtrAddr(ref);
		if (obj) obj->Forward(v);
		rv_ans = Rf_ScalarReal(obj->Counter());
	COREARRAY_CATCH
}

/// convert seconds to time
COREARRAY_DLL_EXPORT SEXP SEQ_SecToTime(SEXP second)
{
	if (!Rf_isNumeric(second))
		Rf_error("'second' should be a numeric vector.");
	const int n = Rf_length(second);
	const double *s = REAL(second);
	SEXP ans = NEW_CHARACTER(n);
	for (int i=0; i < n; i++)
		SET_STRING_ELT(ans, i, Rf_mkChar(time_str(s[i])));
	return ans;
}



// ===========================================================
// Initialize R objects when the package is loaded
// ===========================================================

extern SEXP LANG_NEW_RLE;
extern SEXP LANG_AS_LIST;
extern SEXP OBJ_CompressedList;

COREARRAY_DLL_EXPORT SEXP SEQ_Pkg_Init(SEXP dim_name,
	SEXP proc_cnt, SEXP proc_idx, SEXP block_cnt, SEXP block_idx,
	SEXP lang_eval, SEXP list_val)
{
	// .dim_name
	R_Geno_Dim2_Name = VECTOR_ELT(dim_name, 0);
	R_Geno_Dim3_Name = VECTOR_ELT(dim_name, 1);
	R_Dosage_Name = VECTOR_ELT(dim_name, 2);
	R_Data_Name = VECTOR_ELT(dim_name, 3);
	R_Data_Dim2_Name = VECTOR_ELT(dim_name, 4);
	R_Data_ListClass = VECTOR_ELT(dim_name, 5);
	// process_count, process_index
	R_Process_Count = INTEGER(proc_cnt);
	R_Process_Index = INTEGER(proc_idx);
	// process_block_count, process_block_index
	R_Process_Block_Count = INTEGER(block_cnt);
	R_Process_Block_Index = INTEGER(block_idx);
	// lang_eval
	LANG_NEW_RLE = VECTOR_ELT(lang_eval, 0);
	LANG_AS_LIST = VECTOR_ELT(lang_eval, 1);
	// Compressed Lists in IRanges
	OBJ_CompressedList = list_val;
	// return
	return R_NilValue;
}



// ===========================================================
// the initial function when the package is loaded
// ===========================================================

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName0()
{
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName1(SEXP x)
{
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName2(SEXP x, SEXP y)
{
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName3(SEXP x, SEXP y, SEXP z)
{
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName4(SEXP w, SEXP x, SEXP y, SEXP z)
{
	return R_NilValue;
}

COREARRAY_DLL_EXPORT SEXP SEQ_ExternalName5(SEXP v, SEXP w, SEXP x, SEXP y, SEXP z)
{
	return R_NilValue;
}


/// initialize the package
COREARRAY_DLL_EXPORT void R_init_SeqArray(DllInfo *info)
{
	#define CALL(name, num)	   { #name, (DL_FUNC)&name, num }

	extern void Register_SNPRelate_Functions();

	extern SEXP SEQ_GetData(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_ListVarData(SEXP, SEXP);
	extern SEXP SEQ_ConvBED2GDS(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_MergeAllele(SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_MergeGeno(SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_MergePhase(SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_MergeInfo(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_MergeFormat(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_BApply_Variant(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_Unit_SlidingWindows(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_FindMatchIndex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
		SEXP);

	extern SEXP SEQ_bgzip_create(SEXP);
	extern SEXP SEQ_bgzip_is(SEXP);
	extern SEXP SEQ_bgzip_index(SEXP, SEXP);
	extern SEXP SEQ_bgzip_split(SEXP, SEXP);
    extern SEXP SEQ_ToVCF_Init(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP SEQ_ToVCF_Done();
	extern SEXP SEQ_ToVCF(SEXP);
	extern SEXP SEQ_ToVCF_Di_WrtFmt(SEXP);
	extern SEXP SEQ_ToVCF_Haploid(SEXP);
	extern SEXP SEQ_ToVCF_NoGeno(SEXP);
	extern SEXP SEQ_VCF_NumLines(SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_VCF_Split(SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_VCF_Parse(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

	// FC_ functions from Methods.cpp
	extern SEXP FC_Missing_PerVariant(SEXP);
	extern SEXP FC_Missing_PerSamp(SEXP, SEXP);
	extern SEXP FC_Missing_DS_PerSamp(SEXP, SEXP, SEXP);
	extern SEXP FC_Missing_SampVariant(SEXP, SEXP);
	extern SEXP FC_Missing_DS_SampVariant(SEXP, SEXP, SEXP);
	extern SEXP FC_AF_SetIndex(SEXP, SEXP, SEXP);
	extern SEXP FC_AF_SetAllele(SEXP, SEXP, SEXP);
	extern SEXP FC_AF_List(SEXP);
	extern SEXP FC_AF_Ref(SEXP);
	extern SEXP FC_AF_DS_Ref(SEXP);
	extern SEXP FC_AF_Index(SEXP);
	extern SEXP FC_AF_DS_Index(SEXP);
	extern SEXP FC_AF_Allele(SEXP);
	extern SEXP FC_AF_DS_Allele(SEXP);
	extern SEXP FC_AC_Ref(SEXP);
	extern SEXP FC_AC_DS_Ref(SEXP);
	extern SEXP FC_AC_Index(SEXP);
	extern SEXP FC_AC_DS_Index(SEXP);
	extern SEXP FC_AC_Allele(SEXP);
	extern SEXP FC_AC_DS_Allele(SEXP);
	extern SEXP FC_AlleleCount(SEXP);
	extern SEXP FC_AF_AC_MISS_Init(SEXP, SEXP, SEXP, SEXP);
	extern SEXP FC_AF_AC_MISS_Geno(SEXP);
	extern SEXP FC_AF_AC_MISS_DS(SEXP);
	extern SEXP FC_DigestInit(SEXP);
	extern SEXP FC_DigestDone(SEXP);
	extern SEXP FC_DigestScan(SEXP);
	extern SEXP FC_InitPackedGeno(SEXP);
	extern SEXP FC_SetPackedGenoSxV(SEXP);
	extern SEXP FC_SetPackedGenoVxS(SEXP);
	extern SEXP FC_SetPackedGenoSubsetSxV(SEXP, SEXP, SEXP, SEXP);
	extern SEXP FC_SetPackedGenoSubsetVxS(SEXP, SEXP, SEXP, SEXP);
	extern SEXP SEQ_Get2bGeno(SEXP, SEXP, SEXP, SEXP, SEXP);
	
	// FC_ functions from ConvToGDS.cpp
	extern SEXP FC_GDS2BED(SEXP);
	extern SEXP FC_SNP2GDS_Ref(SEXP);
	extern SEXP FC_SNP2GDS(SEXP);
	extern SEXP FC_Dosage2GDS(SEXP);
	extern SEXP FC_GDS2SNP(SEXP);
	extern SEXP FC_SetNumSamp(SEXP);
	extern SEXP FC_GDS2Dosage(SEXP);

	// test_ functions from pkg_test.cpp
	extern SEXP test_array_popcnt32(SEXP);
	extern SEXP test_array_popcnt64(SEXP, SEXP);
	extern SEXP test_byte_count(SEXP, SEXP);
	extern SEXP test_int8_replace(SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_int32_count(SEXP, SEXP, SEXP);
	extern SEXP test_i8_count(SEXP, SEXP, SEXP);
	extern SEXP test_int32_count2(SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_int8_count2(SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_int32_count3(SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_int8_count3(SEXP, SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_int32_replace(SEXP, SEXP, SEXP, SEXP);
	extern SEXP test_position_index(SEXP, SEXP);

	static R_CallMethodDef callMethods[] =
	{
		CALL(SEQ_Pkg_Init, 7),
		CALL(SEQ_ExternalName0, 0),         CALL(SEQ_ExternalName1, 1),
		CALL(SEQ_ExternalName2, 2),         CALL(SEQ_ExternalName3, 3),
		CALL(SEQ_ExternalName4, 4),         CALL(SEQ_ExternalName5, 5),

		CALL(SEQ_File_Init, 1),             CALL(SEQ_File_Done, 1),
		CALL(SEQ_FilterPushEmpty, 1),       CALL(SEQ_FilterPushLast, 1),
		CALL(SEQ_FilterPop, 1),

		CALL(SEQ_MergeAllele, 4),           CALL(SEQ_MergeGeno, 5),
		CALL(SEQ_MergePhase, 5),            CALL(SEQ_MergeInfo, 6),
		CALL(SEQ_MergeFormat, 6),

		CALL(SEQ_SetSpaceSample, 4),        CALL(SEQ_SetSpaceSample2, 5),
		CALL(SEQ_SetSpaceVariant, 5),       CALL(SEQ_SetSpaceVariant2, 5),
		CALL(SEQ_GetSortedIndex, 2),
		CALL(SEQ_SetSpaceChrom, 8),         CALL(SEQ_SetSpaceAnnotID, 5),

		CALL(SEQ_SplitSelection, 5),        CALL(SEQ_SplitSelectionX, 9),
		CALL(SEQ_GetSpace, 2),
		CALL(SEQ_GetSpaceSample, 1),        CALL(SEQ_GetSpaceVariant, 1),

		CALL(SEQ_Summary, 2),               CALL(SEQ_SummaryChrom, 1),
		CALL(SEQ_System, 0),

		CALL(SEQ_GetData, 7),               CALL(SEQ_ListVarData, 2),
		CALL(SEQ_Apply_Sample, 7),          CALL(SEQ_Apply_Variant, 7),
		CALL(SEQ_BApply_Variant, 7),        CALL(SEQ_Unit_SlidingWindows, 7),
		CALL(SEQ_FindMatchIndex, 10),

		CALL(SEQ_ConvBED2GDS, 6),
		CALL(SEQ_SelectFlag, 2),            CALL(SEQ_ResetChrom, 1),
		CALL(SEQ_ResetPosition, 1),         CALL(SEQ_FindPosition, 5),

		CALL(SEQ_SetProcess, 3),            CALL(SEQ_SetProcessBlock, 2),
		CALL(SEQ_AppendFill, 3),
		CALL(SEQ_ClearVarMap, 1),           CALL(SEQ_ClearVarMapNode, 2),

		CALL(SEQ_bgzip_create, 1),        CALL(SEQ_bgzip_is, 1),
		CALL(SEQ_bgzip_index, 2),         CALL(SEQ_bgzip_split, 2),
		CALL(SEQ_ToVCF_Init, 6),            CALL(SEQ_ToVCF_Done, 0),
		CALL(SEQ_ToVCF, 1),                 CALL(SEQ_ToVCF_Di_WrtFmt, 1),
		CALL(SEQ_ToVCF_Haploid, 1),         CALL(SEQ_ToVCF_NoGeno, 1),
		CALL(SEQ_VCF_NumLines, 5),          CALL(SEQ_VCF_Split, 4),
		CALL(SEQ_VCF_Parse, 6),
		CALL(SEQ_SecToTime, 1),

		CALL(SEQ_Progress, 2),              CALL(SEQ_ProgressAdd, 2),
		CALL(SEQ_Debug, 1),

		// FC_ functions from Methods.cpp
		CALL(FC_Missing_PerVariant, 1),     CALL(FC_Missing_PerSamp, 2),
		CALL(FC_Missing_DS_PerSamp, 3),     CALL(FC_Missing_SampVariant, 2),
		CALL(FC_Missing_DS_SampVariant, 3),
		CALL(FC_AF_SetIndex, 3),            CALL(FC_AF_SetAllele, 3),
		CALL(FC_AF_List, 1),                CALL(FC_AF_Ref, 1),
		CALL(FC_AF_DS_Ref, 1),              CALL(FC_AF_Index, 1),
		CALL(FC_AF_DS_Index, 1),            CALL(FC_AF_Allele, 1),
		CALL(FC_AF_DS_Allele, 1),
		CALL(FC_AC_Ref, 1),                 CALL(FC_AC_DS_Ref, 1),
		CALL(FC_AC_Index, 1),               CALL(FC_AC_DS_Index, 1),
		CALL(FC_AC_Allele, 1),              CALL(FC_AC_DS_Allele, 1),
		CALL(FC_AlleleCount, 1),
		CALL(FC_AF_AC_MISS_Init, 4),        CALL(FC_AF_AC_MISS_Geno, 1),
		CALL(FC_AF_AC_MISS_DS, 1),
		CALL(FC_DigestInit, 1),             CALL(FC_DigestDone, 1),
		CALL(FC_DigestScan, 1),
		CALL(FC_InitPackedGeno, 1),         CALL(FC_SetPackedGenoSxV, 1),
		CALL(FC_SetPackedGenoVxS, 1),
		CALL(FC_SetPackedGenoSubsetSxV, 4), CALL(FC_SetPackedGenoSubsetVxS, 4),
		CALL(SEQ_Get2bGeno, 5),

		// FC_ functions from ConvToGDS.cpp
		CALL(FC_GDS2BED, 1),                CALL(FC_SNP2GDS_Ref, 1),
		CALL(FC_SNP2GDS, 1),                CALL(FC_Dosage2GDS, 1),
		CALL(FC_GDS2SNP, 1),                CALL(FC_SetNumSamp, 1),
		CALL(FC_GDS2Dosage, 1),

		// test_ functions from pkg_test.cpp
		CALL(test_array_popcnt32, 1),       CALL(test_array_popcnt64, 2),
		CALL(test_byte_count, 2),           CALL(test_int8_replace, 4),
		CALL(test_int32_count, 3),          CALL(test_i8_count, 3),
		CALL(test_int32_count2, 4),         CALL(test_int8_count2, 4),
		CALL(test_int32_count3, 5),         CALL(test_int8_count3, 5),
		CALL(test_int32_replace, 4),        CALL(test_position_index, 2),

		{ NULL, NULL, 0 }
	};

	R_registerRoutines(info, NULL, callMethods, NULL, NULL);
	R_useDynamicSymbols(info, FALSE);

	Register_SNPRelate_Functions();
	Init_GDS_Routines();
}

} // extern "C"
