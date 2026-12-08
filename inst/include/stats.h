#ifndef STATS_H
#define STATS_H


#include <cmath>
// cmath includes: NAN

#include <matrix.h>



enum struct StatStatus: int {
    Success                         = 0,
    ErrFullAndReducedModelEq        = -2,
    ErrFullModelSpansSampleSpace    = -3,
    ErrDfReducedModLessThanFullMod  = -4,
    ErrUnknown                      = -5
};


struct Fstat {
    Fstat(): 
        fstat(NAN),
        df_num(0),
        df_denom(0),
        pval(NAN),
        status(StatStatus::ErrUnknown) {};

    double fstat;
    uint32_t df_num;
    uint32_t df_denom;
    double pval;
    StatStatus status;
};


// struct EBlup {
// };


struct OlsResult {
    OlsResult(): sse(0), df(0) {};
    OlsResult(double sse_, int df_): sse(sse_), df(df_) {};
    double sse; // sum squared errors
    uint32_t df;   // degrees of freedom 
};


Fstat calc_fstat(const OlsResult& reduced_mod,
                 const OlsResult& full_mod);

// @brief Compute the sum of squared errors under OLS
// @description Rencher and Schaalje's book "Linear Models in statistics
//  defines the sum squared errors (SSE) as
//
//  SSE = sum_i (y_i - x_i\hat{beta})^2
//      = y^Ty - \hat{\beta}^T X^T y
//
//  Which under the ordinary least squares (OLS) solution to \hat{\beta}
//
//  SSE = y^T (I - H) y
//
//  where
//
//  H = X (X^T X)^{-1} X^T 
//
//  is the projection matrix to the column space of X. I - H is then the 
//  idempotent matrix projecting the data to the residual / error 
//  subspace of the data y.  
//
//  This understanding is important as it is the basis for the approach
//  in the ols_sse_ function.  In this fuction the QR decomposition of
//  matrix x is performed.  The values of the response variable, y, are
//  transformed to the basis defined by Q.  The components of the
//  transformed y that are in the colspace(x) are set to zero.  The 
//  squared vector norm is the sum squared errors.
// @param x Is the n sample x p predictor design matrix
// @param y Is the n sample column vector of sample responses
// @param qr Is the pre-allocated n sample x n sample qr matrix object
// @param yerr Is the pre-allocated n sample column vector for 
//  sample errors
// @return the sum squared errors of the linear model
OlsResult ols_sse_(const matd_t& x, 
        const vecd_t& y,
        vecd_t& yerr,
        qr_t&);


#endif
