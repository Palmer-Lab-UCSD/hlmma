#ifndef RASSOC_H
#define RASSOC_H


// STL headers
#include <cstdint>
#include <cmath>
#include <cstring>

#include <memory>
#include <new>
#include <map>
#include <limits>
#include <functional>


// R headers
#include <Rcpp.h>
#include <RcppEigen.h>

// HWAS headers
#include <status.h>
#include <bcfio.h>
#include <Rbcfio.h>



typedef Eigen::Map<Eigen::MatrixXd> mapmat_t;
typedef Eigen::Map<Eigen::VectorXd> mapvec_t;

template <typename T>
using func_gload_t = std::function<void(Eigen::MatrixXd&,
        bcfio::BcfRecord<T>*)>;

template <typename T>
using func_gload_kernel_t = std::function<void(Eigen::MatrixXd&,
        const T*,
        const uint32_t,
        const uint16_t)>;
//     f_gmat_kernel_t;


enum struct StatStatus: int {
    Success                         = 0,
    ErrFullAndReducedModelEq        = -2,
    ErrFullModelSpansSampleSpace    = -3,
};


struct OlsResult {
    OlsResult(): sse(0), df(0) {};
    OlsResult(double sse_, int df_): sse(sse_), df(df_) {};
    double sse; // sum squared errors
    int df;   // degrees of freedom 
};


struct AssocRec {
    int64_t pos;
    double fstat;
    double df_numerator;
    double df_denom;
    StatStatus status;
};

struct CtgAssociations{
public:
    CtgAssociations()                                   = delete;
    CtgAssociations(const CtgAssociations&)             = delete;
    CtgAssociations(CtgAssociations&&)                  = delete;
    CtgAssociations& operator=(const CtgAssociations&)  = delete;
    CtgAssociations& operator=(CtgAssociations&&)       = delete;

    ~CtgAssociations();

    static std::unique_ptr<CtgAssociations> init(const char* contig,
            uint32_t cap);

    Status update(int64_t pos, 
            const OlsResult& ols_reduced,
            const OlsResult& ols_full);

    Rcpp::String contig_r_str() const;
    Rcpp::NumericMatrix to_r() const;

private:
    Status realloc_();

    CtgAssociations(const char* contig,
            AssocRec* recs,
            uint32_t cap) :
        contig_(contig),
        recs_(recs),
        cap_(cap),
        size_(0) {};

    const char* contig_;

    AssocRec* recs_;

    uint32_t cap_;
    uint32_t size_;
};

typedef std::unique_ptr<CtgAssociations> ctg_assoc_t;

struct Associations {
    Associations(uint32_t mpos_): mpos(mpos_) {};

    CtgAssociations* switch_contig(bcfio::Bcf* bid, uint32_t ctg_rid);
    Rcpp::List to_r();

    uint32_t mpos;
    std::map<uint32_t, ctg_assoc_t> results;
};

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
OlsResult ols_sse_(const Eigen::MatrixXd& x, 
        const Eigen::VectorXd& y,
        Eigen::VectorXd& yerr,
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd>&);


struct MatrixBlock {
    Eigen::Index ridx;
    Eigen::Index cidx;
    Eigen::Index rsize;
    Eigen::Index csize;
};


template <typename T>
func_gload_t<T> select_func_gmat_update(const double row_sum) {

    func_gload_kernel_t<T> kernel;
    
    if (row_sum == 0)
        kernel = [] (Eigen::MatrixXd& gdata, 
                const T* data,
                const uint32_t nrow,
                const uint16_t ncol) {

            for (uint32_t i = 0; i < nrow; i++) {
                for (uint16_t j = 0; j < ncol; j++)
                    gdata(i, j) = data[j];

                data += ncol;
            }
        };
    else {
        kernel = [row_sum] (Eigen::MatrixXd& gdata, 
                const T* data,
                const uint32_t nrow,
                const uint16_t ncol) {

            double empirical_sum = 0;
            double multiplier = 0;
            for (uint32_t i = 0; i < nrow; i++) {
                empirical_sum = 0;
                for (uint16_t j = 0; j < ncol; j++)
                    empirical_sum += static_cast<double>(data[j]);

                multiplier = row_sum / empirical_sum;
                for (uint16_t j = 0; j < ncol; j++)
                    gdata(i, j) = data[j] * multiplier;

                data += ncol;
            }
        };
    }
    
    return [kernel = std::move(kernel)](Eigen::MatrixXd& gdata, 
            bcfio::BcfRecord<T>* brec) {
        kernel(gdata, brec->data, brec->nrow, brec->ncol);
    };
}

//            for (uint16_t j = 0; j < brec->ncol; j++)
//                gdata(i, j) = data[j];
//
// template <typename T>
// void update_genetic_data_matrix_(Eigen::MatrixXd& gdata,
//         const bcfio::BcfRecord<T>* brec) {
// 
// }


// Here we load records, one-at-a-time, for association analysis.
// The resulting F - statistic and position are stored as C++
// STL vectors.  When storing records I rely on C++ std::vector
// deep copy of data.  Moreover, I assume that the contigs in
// the bcf are grouped together.
//
// @param bid is a pointer to the open bcf stream
// @param format_id is th format key for retrieving genetic data from
//  bcf file
// @param y is the transformed phenotypes
// @param x is 
template <typename T>
Rcpp::List run_stream_ctg_assoc_(bcfio::Bcf* bid,
        const char* format_id,
        const Eigen::VectorXd& y,
        const Eigen::MatrixXd& covars,
        const Eigen::MatrixXd& eig_transform,
        func_gload_t<T> func_gmat_update) {


    // Prepare variables and run OLS on reduced model.  
    Eigen::Index nsamps = y.size();

    Eigen::VectorXd ytransformed = eig_transform * y;

    Eigen::Index p_reduced = covars.cols();
    Eigen::MatrixXd x_reduced = eig_transform * covars;

    // Allocate memory for error vector
    Eigen::VectorXd yerr(nsamps);

    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr_reduced(nsamps, 
            p_reduced);
    OlsResult ols_reduced = ols_sse_(x_reduced, 
            ytransformed, 
            yerr, 
            qr_reduced);

    // Prepare genetic data matrices.  The genetic data consists of two
    // matrices.  The first is gdata, it is the matrix that bcf records
    // are copied.  The second is xfull, which is the design matrix of
    // the full model.  The first set of columns are the reduced model
    // (transformed) and the second set are for genetic data.
    // When the genetic data are loaded into gdata, they are
    // transformed by the matrix eig_transform and inserted into the xfull
    // design matrix using Eigen matrix blocks.  Block indices are
    // organized in the MatrixBlock struct.
    uint16_t kfeatures = 0;
    Status status = k_fmt(bid, format_id, &kfeatures);
    if (status != Status::Success)
        Rcpp::stop(status_msg(status));

    Eigen::Index gdata_ncols = static_cast<Eigen::Index>(kfeatures);

    Eigen::Index p_full = p_reduced + gdata_ncols;
    MatrixBlock gblc { 0, p_reduced, nsamps, gdata_ncols };

    Eigen::MatrixXd xfull(nsamps, p_full);
    xfull.block(0, 0, nsamps, p_reduced) = x_reduced;

    Eigen::MatrixXd gdata(nsamps, gdata_ncols);

    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr_full(nsamps, p_full);

    // Prepare for reading records from bcf file
    bcfio::brec_t<T> brec = bcfio::BcfRecord<T>::init();
    if (brec == nullptr)
        Rcpp::stop(status_msg(Status::ErrBcfRecordInvalid));


    // Instantiate contig and position variables
    uint32_t m_pos = 100000;
    if (!bid->pos.empty())
        m_pos = static_cast<uint32_t>(bid->pos.size());

    Associations results { m_pos };
     
    OlsResult ols_full;
     
    status = bcfio::next_record<T>(bid, brec.get(), format_id);
    if (status != Status::Success)
        Rcpp::stop("Could not read bcf data");

    int32_t curr_ctg_rid = brec->rec->rid;
    int32_t prev_ctg_rid = curr_ctg_rid;
    CtgAssociations* curr_res = results.switch_contig(bid, curr_ctg_rid);
    if (curr_res == nullptr)
        Rcpp::stop("this should not be possible");

    // Run the analysis until we have tested all genomic locations
    // specified by the user.

    int64_t pos = 0;
    const uint64_t idx_report_val = 1000;
    REprintf("start association analysis\n");
    for (uint64_t i = 1;; i++) {

        if (i % idx_report_val == 0) {
            Rcpp::checkUserInterrupt();
            REprintf("Positions processed: %" PRIu64 "\n", i);
        }

        // need to +1 as bcf is zero based positions
        pos = brec->rec->pos + 1;
        curr_ctg_rid = brec->rec->rid;

        // Need to switch contigs
        if (prev_ctg_rid != curr_ctg_rid) {
            curr_res = results.switch_contig(bid, curr_ctg_rid);
            if (curr_res == nullptr)
                Rcpp::stop("this should not be possible");
        }

        // update 
        func_gmat_update(gdata, brec.get());
        if (status != Status::Success)
            Rcpp::stop(status_msg(status));

        // transform genetic data and store in xfull design matrix
        xfull.block(gblc.ridx, gblc.cidx, 
                gblc.rsize, gblc.csize) = eig_transform * gdata;

        ols_full = ols_sse_(xfull, ytransformed, yerr, qr_full);
        
        status = curr_res->update(pos, ols_reduced, ols_full);
        if (status != Status::Success)
            Rcpp::stop(status_msg(status));

        prev_ctg_rid = curr_ctg_rid;

        status = bcfio::next_record<T>(bid, brec.get(), format_id);
        if (status != Status::Success)
            break;
    }
    
    if (status != Status::EndOfFile)
        Rcpp::stop(status_msg(Status::ErrParseBcf)); 

    return results.to_r();
}


// @brief Interface between C++ implementation and R function
// @description Users call stream_ctg_assoc function in the file R/assoc.R
//  to run association analysis.  The R function is responsible for basic
//  validation of user input, e.g. checking that the row and column names
//  of data identically enumerate sample names, and estimating variance
//  components.  The variance component estimates are done at the R level
//  as the run-time requirements are not as strict as are those for 
//  association analysis. This function is responsible for converting Rcpp
//  objects to Eigen data types for the actual computation. The
//  computation is run by run_stream_ctg_assoc_ C++ function.
// @param bconn is a Rxpp::XPtr to an open Bcf file
// @param phenotypes vector of sample phenotypes
// @param 
Rcpp::List stream_ctg_assoc_(bconn_t bconn,
        const char* format_id,
        const Rcpp::NumericVector& phenotypes,
        const Rcpp::NumericMatrix& covariates,
        const Rcpp::NumericMatrix& grm,
        const Rcpp::List& var_components,
        const double row_sum);


Rcpp::List assoc_no_covars_(const Rcpp::NumericMatrix&,
        const Rcpp::NumericVector& phenotypes,
        const Rcpp::NumericMatrix& grm,
        const Rcpp::List& var_components);

#endif
