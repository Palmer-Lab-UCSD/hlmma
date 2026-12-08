
#include <stats.h>


Fstat calc_fstat(const OlsResult& reduced_mod,
                 const OlsResult& full_mod) {

    Fstat rec {}; 

    rec.df_num = reduced_mod.df - full_mod.df;
    rec.df_denom = full_mod.df;

    if (reduced_mod.df < full_mod.df) {
        rec.status = StatStatus::ErrDfReducedModLessThanFullMod;
        return rec;
    }

    // Cases:
    //
    // The full model does not contain any information not in covariates.
    // This is detected by the degrees-of-freedom of both models being
    // equivalent.  Claude states that NaN is the appropriate result as
    // we can not attribute the association to either genetics or 
    // covariates
    if (reduced_mod.df == full_mod.df) {
        rec.status = StatStatus::ErrFullAndReducedModelEq;
        return rec;
    }

    if (full_mod.df == 0) {
        rec.status = StatStatus::ErrFullModelSpansSampleSpace;
        return rec;
    }

    // TODO: over / underflow
    rec.fstat = (reduced_mod.sse - full_mod.sse) / rec.df_num;
    rec.fstat = rec.fstat * rec.df_denom / full_mod.sse;
    rec.pval = R::pf(rec.fstat, 
                rec.df_num,
                rec.df_denom,
                false,
                false);
    
    rec.status = StatStatus::Success;

    return rec;
}


OlsResult ols_sse_(const matd_t& x,
        const vecd_t& y,
        vecd_t& yerr,
        qr_t& qr) {

    qr.compute(x); 
    uint32_t rank = static_cast<uint32_t>(qr.rank());
    uint32_t nsamps = static_cast<uint32_t>(y.size());

    // Recall that householderQ does not return the dense n x n
    // matrix Q of the QR decomposition.  Instead it has an optimized
    // internal representation that we usee for transforming y
    yerr = qr.householderQ().transpose() * y;

    // In the new basis, yerr is is organized so that the first 
    // rank r values correspond to the column space of design
    // matrix x.  The complement set of values correspond to the 
    // subspace of the data and complment to the colspace(x).  
    // Consequently, if we set the components of yerr in the colspace(x)
    // to zero and compute the squared vector norm, the resulting 
    // scalar is the sum squared errors.
    yerr.head(rank).setZero();

    return OlsResult(yerr.squaredNorm(), nsamps - rank);
}
