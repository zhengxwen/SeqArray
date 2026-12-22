// ===========================================================
//
// ConvGEN2GDS.cpp: format conversion from Oxford GEN to GDS
//
// Copyright (C) 2026    Xiuwen Zheng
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

#include <vector>
#include <string>
#include <cstdlib>
#include <cerrno>
#include <climits>
#include "Index.h"

using namespace std;
using namespace SeqArray;


namespace
{

/// buffered line reader from an R connection object
class CGenLineReader
{
public:
	CGenLineReader(SEXP conn): Buffer(65536)
	{
		File = R_GetConnection(conn);
		Ptr = End = &Buffer[0];
	}

	/// read a line without the end-of-line characters, false if end of file
	bool GetLine(string &line)
	{
		line.clear();
		bool has_text = false;
		while (true)
		{
			if (Ptr >= End)
			{
				if (!Fill()) break;
			}
			char *p = (char*)memchr(Ptr, '\n', End - Ptr);
			if (p)
			{
				line.append(Ptr, p - Ptr);
				Ptr = p + 1;
				has_text = true;
				break;
			}
			line.append(Ptr, End - Ptr);
			Ptr = End;
			has_text = true;
		}
		if (!line.empty() && line[line.size()-1] == '\r')
			line.resize(line.size() - 1);
		return has_text;
	}

private:
	Rconnection File;     ///< R connection object
	vector<char> Buffer;  ///< reading buffer
	char *Ptr, *End;      ///< the current and end pointers in Buffer

	bool Fill()
	{
		char *base = &Buffer[0];
		size_t n = 0;
		// the data already buffered by R
		if (File->buff)
		{
			size_t m = File->buff_stored_len - File->buff_pos;
			if (m > Buffer.size()) m = Buffer.size();
			if (m > 0)
			{
				memcpy(base, File->buff + File->buff_pos, m);
				File->buff_pos += m;
				n = m;
			}
		}
		if (n < Buffer.size())
			n += R_ReadConnection(File, base + n, Buffer.size() - n);
		Ptr = base; End = base + n;
		return n > 0;
	}
};


/// split a line by spaces or tabs
class CGenTokenizer
{
public:
	CGenTokenizer(string &line)
	{
		p = &line[0]; end = p + line.size();
	}
	/// the next token terminated by '\0', or NULL if no more token
	inline const char *Next()
	{
		while (p < end && (*p==' ' || *p=='\t')) p++;
		if (p >= end) return NULL;
		char *s = p;
		while (p < end && *p!=' ' && *p!='\t') p++;
		if (p < end) *p++ = 0;  // line[size()] is already '\0'
		return s;
	}
private:
	char *p, *end;
};


static void chkIntFn(void *dummy) { R_CheckUserInterrupt(); }

static inline bool CheckInterrupt()
{
	return (R_ToplevelExec(chkIntFn, NULL) == FALSE);
}

}


extern "C"
{
// ======================================================================
// Oxford GEN --> SeqArray GDS
// ======================================================================

/// parse an Oxford GEN file and append the variants to the GDS file
/// \param Conn       an R connection object
/// \param GDSRoot    the root node of the GDS file
/// \param Param      list(sample.num, num.lead, chr, variant.start,
///                   threshold, gt, ds, gp)
/// \return           the number of variants
COREARRAY_DLL_EXPORT SEXP SEQ_GEN_Parse(SEXP Conn, SEXP GDSRoot, SEXP Param)
{
	COREARRAY_TRY

		const size_t nSamp = Rf_asInteger(RGetListElement(Param, "sample.num"));
		// 5 or 6 (with chromosome in the first column)
		const int nLead = Rf_asInteger(RGetListElement(Param, "num.lead"));
		if (nLead != 5 && nLead != 6)
			throw ErrSeqArray("Invalid number of leading columns.");
		// chromosome code (NA: from the file)
		SEXP ChrCode = RGetListElement(Param, "chr");
		const bool use_chr_code = (STRING_ELT(ChrCode, 0) != NA_STRING);
		const string chr_code = use_chr_code ?
			CHAR(STRING_ELT(ChrCode, 0)) : "";
		C_Int32 variant_id = (C_Int32)
			Rf_asReal(RGetListElement(Param, "variant.start"));
		const double threshold = Rf_asReal(RGetListElement(Param, "threshold"));
		const bool if_gt = Rf_asLogical(RGetListElement(Param, "gt")) == TRUE;
		const bool if_ds = Rf_asLogical(RGetListElement(Param, "ds")) == TRUE;
		const bool if_gp = Rf_asLogical(RGetListElement(Param, "gp")) == TRUE;

		// GDS nodes
		PdGDSObj Root = GDS_R_SEXP2Obj(GDSRoot, FALSE);
		PdAbstractArray varIdx = GDS_Node_Path(Root, "variant.id", TRUE);
		PdAbstractArray varChr = GDS_Node_Path(Root, "chromosome", TRUE);
		PdAbstractArray varPos = GDS_Node_Path(Root, "position", TRUE);
		PdAbstractArray varAllele = GDS_Node_Path(Root, "allele", TRUE);
		PdAbstractArray varRSID = GDS_Node_Path(Root, "annotation/id", TRUE);
		PdAbstractArray varSNPID =
			GDS_Node_Path(Root, "annotation/info/SNPID", TRUE);
		PdAbstractArray varGeno=NULL, varGenoIdx=NULL, varPhase=NULL;
		if (if_gt)
		{
			varGeno = GDS_Node_Path(Root, "genotype/data", TRUE);
			varGenoIdx = GDS_Node_Path(Root, "genotype/@data", TRUE);
			varPhase = GDS_Node_Path(Root, "phase/data", TRUE);
		}
		PdAbstractArray varDS=NULL, varDSIdx=NULL;
		if (if_ds)
		{
			varDS = GDS_Node_Path(Root, "annotation/format/DS/data", TRUE);
			varDSIdx = GDS_Node_Path(Root, "annotation/format/DS/@data", TRUE);
		}
		PdAbstractArray varGP=NULL, varGPIdx=NULL;
		if (if_gp)
		{
			varGP = GDS_Node_Path(Root, "annotation/format/GP/data", TRUE);
			varGPIdx = GDS_Node_Path(Root, "annotation/format/GP/@data", TRUE);
		}

		// buffers
		vector<C_UInt8> geno(if_gt ? 2*nSamp : 0);
		vector<C_UInt8> phase(if_gt ? nSamp : 0, 0);
		vector<double> ds(if_ds ? nSamp : 0);
		vector<double> gp(if_gp ? 3*nSamp : 0);
		string line, chr, allele;
		line.reserve(65536);

		CGenLineReader RL(Conn);
		C_Int64 line_num = 0;
		int num_variant = 0;
		const char *s;

		while (RL.GetLine(line))
		{
			line_num ++;
			if ((line_num & 0x3FF) == 0)
			{
				if (CheckInterrupt())
					throw ErrSeqArray("Interrupted by the user.");
			}
			CGenTokenizer tk(line);
			const char *col1 = tk.Next();
			if (!col1) continue;  // skip a blank line

			#define GEN_NEXT(s)    \
				if (!(s = tk.Next())) \
					throw ErrSeqArray("line %lld: should have %d columns.", \
						(long long)line_num, (int)(nLead + 3*nSamp));

			// chromosome
			const char *snp_id = col1;
			if (nLead == 6)
			{
				chr = col1;
				GEN_NEXT(snp_id)
			}
			if (use_chr_code)
			{
				chr = chr_code;
			} else if (nLead == 5)
			{
				// SNP ID: CHROM:POS_REF_ALT (e.g., bcftools)
				const char *p = strchr(snp_id, ':');
				if (!p || p == snp_id)
				{
					throw ErrSeqArray(
						"line %lld: no chromosome in SNP ID '%s', please specify 'chr.code'.",
						(long long)line_num, snp_id);
				}
				chr.assign(snp_id, p - snp_id);
			}
			GDS_Array_AppendData(varChr, 1, &chr, svStrUTF8);
			GDS_Array_AppendData(varIdx, 1, &variant_id, svInt32);
			variant_id ++;
			{
				string ss(snp_id);
				GDS_Array_AppendData(varSNPID, 1, &ss, svStrUTF8);
			}

			// rs ID
			GEN_NEXT(s)
			{
				string ss(s);
				GDS_Array_AppendData(varRSID, 1, &ss, svStrUTF8);
			}
			// position
			GEN_NEXT(s)
			{
				char *e;
				errno = 0;
				long v = strtol(s, &e, 10);
				if (*e != 0 || e == s || errno != 0 || v < INT_MIN || v > INT_MAX)
				{
					throw ErrSeqArray("line %lld: invalid position '%s'.",
						(long long)line_num, s);
				}
				C_Int32 pos = v;
				GDS_Array_AppendData(varPos, 1, &pos, svInt32);
			}
			// allele A and B
			GEN_NEXT(s)
			allele = s;
			GEN_NEXT(s)
			allele.push_back(',');
			allele.append(s);
			GDS_Array_AppendData(varAllele, 1, &allele, svStrUTF8);

			// probabilities of AA, AB, BB for each sample
			for (size_t i=0; i < nSamp; i++)
			{
				double p[3];
				for (int k=0; k < 3; k++)
				{
					GEN_NEXT(s)
					char *e;
					p[k] = strtod(s, &e);
					if (*e != 0 || e == s)
					{
						throw ErrSeqArray(
							"line %lld: invalid probability '%s' of sample %d.",
							(long long)line_num, s, (int)(i+1));
					}
				}
				// missing if all zero or not a number
				const bool miss = !R_FINITE(p[0]) || !R_FINITE(p[1]) ||
					!R_FINITE(p[2]) || (p[0]==0 && p[1]==0 && p[2]==0);
				if (if_gt)
				{
					// the genotype with the largest probability
					int g = 3;  // missing
					if (!miss)
					{
						if (p[0] >= p[1])
							g = (p[0] >= p[2]) ? 0 : 2;
						else
							g = (p[1] >= p[2]) ? 1 : 2;
						if (p[g] < threshold) g = 3;
					}
					C_UInt8 *pg = &geno[2*i];
					switch (g)
					{
						case 0:  pg[0] = 0; pg[1] = 0; break;
						case 1:  pg[0] = 0; pg[1] = 1; break;
						case 2:  pg[0] = 1; pg[1] = 1; break;
						default: pg[0] = 3; pg[1] = 3;
					}
				}
				if (if_ds)
					ds[i] = miss ? R_NaN : (p[1] + 2*p[2]);
				if (if_gp)
				{
					for (int k=0; k < 3; k++)
						gp[k*nSamp + i] = miss ? R_NaN : p[k];
				}
			}
			if (tk.Next())
			{
				throw ErrSeqArray("line %lld: should have %d columns.",
					(long long)line_num, (int)(nLead + 3*nSamp));
			}
			#undef GEN_NEXT

			// write
			if (if_gt)
			{
				GDS_Array_AppendData(varGeno, 2*nSamp, &geno[0], svUInt8);
				C_UInt8 one = 1;
				GDS_Array_AppendData(varGenoIdx, 1, &one, svUInt8);
				GDS_Array_AppendData(varPhase, nSamp, &phase[0], svUInt8);
			}
			if (if_ds)
			{
				GDS_Array_AppendData(varDS, nSamp, &ds[0], svFloat64);
				C_Int32 one = 1;
				GDS_Array_AppendData(varDSIdx, 1, &one, svInt32);
			}
			if (if_gp)
			{
				GDS_Array_AppendData(varGP, 3*nSamp, &gp[0], svFloat64);
				C_Int32 three = 3;
				GDS_Array_AppendData(varGPIdx, 1, &three, svInt32);
			}
			num_variant ++;
		}

		rv_ans = Rf_ScalarInteger(num_variant);

	COREARRAY_CATCH
}

} // extern "C"
