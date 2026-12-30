// ===========================================================
//
// ReadByVariant.h: Read data variant by variant
//
// Copyright (C) 2013-2024    Xiuwen Zheng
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


namespace SeqArray
{

using namespace Vectorization;


// =====================================================================

/// Object for reading basic variables variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Basic: public CApply_Variant
{
protected:
	C_SVType SVType;
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_Basic(CFileInfo &File, const char *var_name);
	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading positions variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Pos: public CApply_Variant
{
protected:
	CPositionCache *PosCache;  ///< positions cached in a sliding window
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_Pos(CFileInfo &File);
	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading chromosomes variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Chrom: public CApply_Variant
{
protected:
	CChromIndex *ChromIndex;
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_Chrom(CFileInfo &File);
	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


// =====================================================================

/// Object for reading genotypes variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Geno: public CApply_Variant
{
protected:
	CGenoIndex *GenoIndex;  ///< indexing genotypes
	CGenoIndex::TCursor *IdxCursor;  ///< the cursor used in GenoIndex
	ssize_t SiteCount;  ///< the total number of entries at a site
	ssize_t CellCount;  ///< the selected number of entries at a site
	int UseRaw;  ///< whether use RAW type: FALSE, int; TRUE, raw; NA: auto
	TSelection::TSampStruct *pSampSel;   ///< the structure for selected samples
	VEC_AUTO_PTR ExtPtr;  ///< a pointer to the additional buffer
	SEXP VarIntGeno;    ///< genotype R integer object
	SEXP VarRawGeno;    ///< genotype R RAW object
	bool InThread;      ///< if true, set RawTruncated instead of an R warning
	bool RawTruncated;  ///< whether RAW is not sufficient to store genotypes

	inline int _ReadGenoData(int *Base);
	inline C_UInt8 _ReadGenoData(C_UInt8 *Base);

public:
	ssize_t SampNum;  ///< the number of selected samples
	int Ploidy;       ///< ploidy

	/// constructor
	CApply_Variant_Geno();
	CApply_Variant_Geno(CFileInfo &File, int use_raw);

	void Init(CFileInfo &File, int use_raw);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
	/// whether to use INTEGER instead of RAW for any of the selected variants
	bool NeedIntType();
	/// whether to use INTEGER instead of RAW for the current variant
	bool IsIntType();

	/// read genotypes in 32-bit integer
	void ReadGenoData(int *Base);
	/// read genotypes in unsigned 8-bit intetger
	void ReadGenoData(C_UInt8 *Base);
};


// =====================================================================

/// Object for reading genotypes (dosages) variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Dosage: public CApply_Variant_Geno
{
protected:
	SEXP VarIntDosage;     ///< dosage R integer object
	SEXP VarRawDosage;     ///< dosage R RAW object
	VEC_AUTO_PTR ExtPtr2;  ///< a pointer to the additional buffer for dosages
	bool IsAlt;            ///< if true, ReadData() returns the dosage of alternative alleles
	bool IsAlt2;           ///< if IsAlt=true && IsAlt2==true, ReadData() returns
	                       ///  the dosage of alternative alleles allowing partially missing
public:
	/// constructor
	CApply_Variant_Dosage(CFileInfo &File, int use_raw, bool alt, bool alt2);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);

	/// read dosages in 32-bit integer
	void ReadDosage(int *Base);
	/// read dosages of alternative alleles in 32-bit integer
	void ReadDosageAlt(int *Base);
	/// read dosages of alternative alleles in 32-bit integer, allowing partial missing
	void ReadDosageAlt_p(int *Base);
	/// read dosages in unsigned 8-bit intetger
	void ReadDosage(C_UInt8 *Base);
	/// read dosages of alternative alleles in unsigned 8-bit intetger
	void ReadDosageAlt(C_UInt8 *Base);
	/// read dosages of alternative alleles in unsigned 8-bit intetger, allowing partial missing
	void ReadDosageAlt_p(C_UInt8 *Base);
};


/// the warning if more than 4 2-bit sub-entries are stored in RAW
extern COREARRAY_DLL_LOCAL const char *WARN_RAW_GENO;

/// Object for reading genotypes or dosages of the selected variants with
///     multiple threads
class COREARRAY_DLL_LOCAL CGenoThreads
{
public:
	/// the function called by the i-th thread for the idx-th selected variant,
	///     which is the current variant of 'Var'; it should not call any R
	///     function
	typedef void (*TProc)(CApply_Variant_Dosage &Var, C_Int64 idx, int i,
		void *param);

	/// constructor, called by the main thread; no R function should be called
	///     until the object is destroyed, since an R error does not call the
	///     destructor which closes the additional files
	CGenoThreads(CFileInfo &File, int use_raw, int num_thread);
	/// destructor
	~CGenoThreads();
	/// the number of threads including the main thread
	inline int NumThread() const { return Vars.size(); }
	/// return true if RAW is not sufficient to store the genotypes read before
	bool RawTruncated() const;
	/// call proc() for each of the selected variants, and wait for all of the
	///     threads; the variants with the same idx/unit are in the same thread
	void Run(TProc proc, void *param, int unit=1);

private:
	/// the object of a thread, using its own GDS node and cursor
	class CVar: public CApply_Variant_Dosage
	{
	public:
		friend class CGenoThreads;
		CVar(CFileInfo &File, int use_raw);
	private:
		CGenoIndex::TCursor OwnCursor;
		C_Int64 Idx;    ///< the index of the first one in the selected variants
		C_Int64 Count;  ///< the number of variants to be read
	};

	CFileInfo &_File;
	CThreadNodes *Nodes;  ///< the GDS node of each thread
	vector<CVar*> Vars;   ///< the object of each thread
	TProc _Proc;    ///< used in Run()
	void *_Param;   ///< used in Run()

	/// release the objects, and close the additional files
	void Clear();
	/// the function called by each thread
	static void ThreadProc(PdAbstractArray node, int i, void *param);
	// not copyable
	CGenoThreads(const CGenoThreads &);
	CGenoThreads &operator= (const CGenoThreads &);
};


// =====================================================================

/// Object for reading phasing information variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Phase: public CApply_Variant
{
protected:
	ssize_t SiteCount;  ///< the total number of entries at a site
	ssize_t CellCount;  ///< the selected number of entries at a site
	bool UseRaw;  ///< whether use RAW type
	vector<C_BOOL> Selection;  ///< the buffer of selection
	SEXP VarPhase;  ///< genotype R object

public:
	ssize_t SampNum;  ///< the number of selected samples
	int Ploidy;       ///< ploidy

	/// constructor
	CApply_Variant_Phase();
	CApply_Variant_Phase(CFileInfo &File, bool use_raw);

	void Init(CFileInfo &File, bool use_raw);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


// =====================================================================

/// Object for reading info variables variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Info: public CApply_Variant
{
protected:
	CIndex *VarIndex;  ///< indexing the format variable
	C_SVType SVType;        ///< data type for GDS reading
	C_Int32 BaseNum;        ///< if 2-dim, the size of the first dimension
	map<int, SEXP> VarList;  ///< a list of SEXP variables

public:
	/// constructor
	CApply_Variant_Info(CFileInfo &File, const char *var_name);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


// =====================================================================

/// Object for reading format variables variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_Format: public CApply_Variant
{
protected:
	CIndex *VarIndex;  ///< indexing the format variable
	ssize_t _TotalSampNum;  ///< the total number of samples

	C_SVType SVType;        ///< data type for GDS reading
	C_BOOL *SelPtr[2];      ///< pointers to selection
	map<int, SEXP> VarList;  ///< a list of SEXP variables

public:
	ssize_t SampNum;  ///< the number of selected samples

	/// constructor
	CApply_Variant_Format();
	CApply_Variant_Format(CFileInfo &File, const char *var_name);

	void Init(CFileInfo &File, const char *var_name);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


// =====================================================================

/// Object for calculating the number of distinct alleles variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_NumAllele: public CApply_Variant
{
private:
	string strbuf;
protected:
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_NumAllele(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
	int GetNumAllele();
};


/// Object for reading the reference allele variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_RefAllele: public CApply_Variant
{
private:
	string strbuf;
protected:
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_RefAllele(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading the alternative allele(s) variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_AltAllele: public CApply_Variant
{
private:
	string strbuf;
protected:
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_AltAllele(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading chromosome:position variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_ChromPos: public CApply_Variant
{
protected:
	CChromIndex *ChromIndex;
	CPositionCache *PosCache;  ///< positions cached in a sliding window
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_ChromPos(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading chromosome:position_allele variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_ChromPosAllele: public CApply_Variant
{
private:
	string strbuf;
protected:
	CChromIndex *ChromIndex;
	CPositionCache *PosCache;  ///< positions cached in a sliding window
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_ChromPosAllele(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};


/// Object for reading the 1-based variant index variant by variant
class COREARRAY_DLL_LOCAL CApply_Variant_VariantIndex: public CApply_Variant
{
protected:
	SEXP VarNode;  ///< R object
public:
	/// constructor
	CApply_Variant_VariantIndex(CFileInfo &File);

	virtual void ReadData(SEXP val);
	virtual SEXP NeedRData(int &nProtected);
};

}


extern "C"
{

/// Apply functions over margins on a working space
COREARRAY_DLL_EXPORT SEXP SEQ_Apply_Variant(SEXP gdsfile, SEXP var_name,
	SEXP FUN, SEXP as_is, SEXP var_index, SEXP param, SEXP rho);

} // extern "C"
