#include "snpomatic.h"

#define MINOCCUR 1

void TAlignmentOutput::init ( TChromosome *_chr , bool _compact ) {
	chr = _chr ;
	compact_mode = _compact ;
	chr_len_cached = chr->sequence.length() ;
	align_full.assign ( chr_len_cached , false ) ;
	
	if ( compact_mode ) {
		align = NULL ;
		qalign = NULL ;
		align_size = 0 ;
		size_t alloc_pos = chr_len_cached + (size_t)READ_CHAR_BUFFER ;
		mask_lo.assign ( alloc_pos , 0ULL ) ;
		mask_hi.assign ( alloc_pos , (uint8_t)0 ) ;
		return ;
	}
	
	align_size = ((size_t)MAXLINES) * chr_len_cached ;
	size_t alloc_size = align_size + ((size_t)MAXLINES) * ((size_t)READ_CHAR_BUFFER) ;
	align = new char[alloc_size] ;
	qalign = new char[alloc_size] ;
	
	for ( size_t i = 0 ; i < alloc_size ; i++ ) align[i] = qalign[i] = ' ' ;
}

void TAlignmentOutput::add_align_compact ( uint seql , uint pos ) {
	if ( pos >= chr_len_cached || align_full[pos] || seql == 0 ) return ;
	size_t p0 = (size_t)pos ;
	size_t p1 = ( seql >= 2 ) ? ( p0 + (size_t)( seql / 2 ) - 1 ) : p0 ;
	size_t p2 = p0 + (size_t)seql - 1 ;
	int lane = MAXLINES ;
	uint64_t occ_lo = mask_lo[p0] | mask_lo[p1] | mask_lo[p2] ;
	if ( occ_lo != ~0ULL ) {
		lane = __builtin_ctzll ( ~occ_lo ) ;
	} else {
		uint8_t occ_hi = (uint8_t)( ( mask_hi[p0] | mask_hi[p1] | mask_hi[p2] ) | 0xC0U ) ;
		if ( occ_hi == 0xFFU ) {
			align_full[pos] = true ;
			return ;
		}
		lane = 64 + __builtin_ctz ( (unsigned int)( ( ~occ_hi ) & 0x3FU ) ) ;
	}
	size_t end_pos = p0 + (size_t)seql ;
	if ( end_pos > chr_len_cached ) end_pos = chr_len_cached ;
	if ( lane < 64 ) {
		uint64_t bit = 1ULL << lane ;
		uint64_t *mlo = mask_lo.data() ;
		for ( size_t q = p0 ; q < end_pos ; q++ ) mlo[q] |= bit ;
	} else {
		uint8_t bit = (uint8_t)( 1U << ( lane - 64 ) ) ;
		uint8_t *mhi = mask_hi.data() ;
		for ( size_t q = p0 ; q < end_pos ; q++ ) mhi[q] |= bit ;
	}
}

static inline char *append_u32_ascii ( char *dst , uint32_t val ) {
	char tmp[16] ;
	int n = 0 ;
	do {
		tmp[n++] = (char)( '0' + ( val % 10 ) ) ;
		val /= 10 ;
	} while ( val > 0 ) ;
	while ( n > 0 ) *dst++ = tmp[--n] ;
	return dst ;
}

void TAlignmentOutput::show_pileup_v2 ( FILE *pileup_v2 ) {
	if ( !pileup_v2 ) return ;
	const size_t BUF_CAP = 4 * 1024 * 1024 ;
	vector <char> outbuf ( BUF_CAP + 4096 ) ;
	size_t fill = 0 ;
	const char *cname = chr->name.c_str() ;
	const size_t clen = chr->name.length() ;
	const uint64_t *mlo = mask_lo.data() ;
	const uint8_t *mhi = mask_hi.data() ;
	for ( size_t base = 0 ; base < chr_len_cached ; base++ ) {
		uint32_t cnt = (uint32_t)__builtin_popcountll ( mlo[base] ) + (uint32_t)__builtin_popcount ( (unsigned int)( mhi[base] & 0x3FU ) ) ;
		char *p = outbuf.data() + fill ;
		memcpy ( p , cname , clen ) ;
		p += clen ;
		*p++ = ':' ;
		p = append_u32_ascii ( p , (uint32_t)( base + 1 ) ) ;
		*p++ = ':' ;
		if ( cnt > 0 ) {
			p = append_u32_ascii ( p , cnt ) ;
		}
		*p++ = '\n' ;
		fill = (size_t)( p - outbuf.data() ) ;
		if ( fill >= BUF_CAP ) {
			fwrite ( outbuf.data() , 1 , fill , pileup_v2 ) ;
			fill = 0 ;
		}
	}
	if ( fill > 0 ) {
		fwrite ( outbuf.data() , 1 , fill , pileup_v2 ) ;
	}
}

void TAlignmentOutput::add_align ( const string &seq , const string &quality , uint pos , int chromosome ) {
	if ( align_full[pos] ) return ;
	int lane , seql = seq.length() ;
	for ( lane = 0 ; lane < MAXLINES ; lane++ ) {
		if ( align[twotoone(lane,pos)] + align[twotoone(lane,pos+seql/2-1)] + align[twotoone(lane,pos+seql-1)] == 96 ) break ;
	}
	
	if ( lane >= MAXLINES ) {
		align_full[pos] = true ;
		return ; // HARD CUT OFF
	}
	
	for ( int i = 0 ; i < seql ; i++ ) {
		size_t p = twotoone(lane,pos+i) ;
		if ( p >= align_size ) continue ;
		align[p] = seq[i] ;
		qalign[p] = quality[i] ;
	}
}

void TAlignmentOutput::show_pileup ( FILE *pileup , bool snps_only ) {
	int search_snps = 0 , found_snps = 0 , bogus = 0 ;
	uint base , l , cnt , lastns ; size_t p ;
	uchar common ;
	char *s2 = new char[MAXLINES+5] ;
	char *s3 = new char[MAXLINES+5] ;
	char *t , *u ;
	
	uint count[256] ;

	for ( base = 0 ; base < chr->sequence.length() ; base++ ) {
		if ( snps_only && !isIUPAC[chr->sequence[base]] ) continue ;
		if ( isIUPAC[chr->sequence[base]] ) search_snps++ ;
		count['A']=count['C']=count['G']=count['T']=0 ;
		cnt = 0 ;
		common = ' ' ;
		lastns = 0 ;
		p = twotoone(0,base) ;
		t = s2 ;
		u = s3 ;
		char *c = align + p ;
		char *q = qalign + p ;
		for ( l = 0 ; l < MAXLINES ; l++ , c++ , q++ ) {
			if ( *c && *c != ' ' ) {
				lastns = l ;
				cnt++ ;
				count[*c]++ ;
				common = MERGE_IUPAC ( *c , common ) ;
				if ( *q < MINQUAL + 33 ) *t++ = to_lc[*c] ;
				else *t++ = *c ;
				*u++ = *q ;
			} else {
				*t++ = ' ' ;
				*u++ = ' ' ;
			}
		}
		s2[lastns+1] = 0 ;
		s3[lastns+1] = 0 ;
		
		bool confirmed_snp = false ;
		uint n = 0 ;
		if ( count['A'] >= MINOCCUR ) n++ ;
		if ( count['C'] >= MINOCCUR ) n++ ;
		if ( count['G'] >= MINOCCUR ) n++ ;
		if ( count['T'] >= MINOCCUR ) n++ ;
		if ( n > 1 ) {
			confirmed_snp = true ;
			found_snps++ ;
		}
		
/*		
		if ( common != ' ' && isIUPAC[common] ) {
			confirmed_snp = true ;
			found_snps++ ;
		}
*/

		if ( common != ' ' && isIUPAC[common] && !isIUPAC[chr->sequence[base]] ) bogus++ ;

		if ( snps_only && common == ' ' ) continue ;
		
		char mark = confirmed_snp ? '*' : ' ' ;
		
		string ref ;
		if ( !chr->original_sequence.empty() ) {
			ref += chr->original_sequence[base] ;
			ref += "\t" ;
		}
		ref += chr->sequence[base] ;

		fprintf ( pileup , "%s\t%s\t%d\t%c%c\t%d\t" , chr->name.c_str() , ref.c_str() , base+1 , common , mark , cnt ) ;
		fprintf ( pileup , "%s\t%s\n" , s2 , s3 ) ;
	}
}
