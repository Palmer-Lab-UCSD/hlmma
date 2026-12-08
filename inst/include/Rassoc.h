#ifndef RASSOC_H
#define RASSOC_H


// RcppEigen is part of matrix.h

// HWAS headers
#include <matrix.h>
#include <status.h>
#include <bcfio.h>
#include <Rbcfio.h>
#include <tables.h>
#include <stats.h>

// STL headers
#include <cstdint>
#include <cmath>
#include <cstring>

#include <memory>
#include <new>
#include <map>
#include <limits>
#include <functional>



template <typename T>
using func_gload_t = std::function<Status(matd_t&,bcfio::BcfRecord<T>*)>;

template <typename T>
using func_gload_kernel_t = std::function<void(matd_t&,
        const T*,
        const uint32_t,
        const uint16_t)>;
//     f_gmat_kernel_t;


struct MatrixBlock {
    idx_t ridx;
    idx_t cidx;
    idx_t rsize;
    idx_t csize;
};


// @brief Get function that copies data from BcfRecord to matd_t
// @description Genetic data that are loaded for association analysis
//  exists in, at least, two types.  The first is that the N sample
//  by K dimensional genetic data matrix X have no constraints and can
//  be copied.  The second is that for any sample i the sum over values
//  K, \sum_{k=1}^K X_{ik} = C, is equal to a constant C.  This
//  has implications in the rank of subsequent statistical design 
//  matrices.  An issue that I have come accross in data of type two is
//  that they are sometimes written to file to fixed decimal places.  This 
//  means that the sum over K for each samples i will not necessarily be 
//  equal to the expected constant.  As such, I have added an the argument
//  row_sum so that the user may specify the value that the data are expected 
//  to satisfy.  Data that do not satisfy the row_sum are rescaled to do so.  
//  This function picks the function for copying data based upon row_sum
//  value.
// @param row_sum is a number >= 0. 0 indicates that no rescaling of 
//  data is to be conducted.  Otherwise rescale data so that the sum
//  of each row is row_sum
// @return a function to  be used to copy data from BcfRecord to matrix
template <typename T>
func_gload_t<T> select_func_gmat_update(const double row_sum) {

    func_gload_kernel_t<T> kernel;
    
    if (row_sum == 0)
        kernel = [] (matd_t& gdata, 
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
        kernel = [row_sum] (matd_t& gdata, 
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
    
    return [kernel = std::move(kernel)](matd_t& gdata, 
            bcfio::BcfRecord<T>* brec) {

        if (brec == nullptr)
            return Status::ErrInvalidInput;

        if (static_cast<uint32_t>(gdata.rows()) != brec->nrow)
            return Status::ErrInvalidInput;

        if (static_cast<uint16_t>(gdata.cols()) != brec->ncol)
            return Status::ErrInvalidInput;

        kernel(gdata, brec->data, brec->nrow, brec->ncol);

        return Status::Success;
    };
}


// Here we load records, one-at-a-time, for association analysis.
// The resulting F - statistic and position are stored as C++
// STL vectors.  When storing records I rely on C++ std::vector
// deep copy of data.  Moreover, I assume that the contigs in
// the bcf are grouped together.
//
// @param bid is a pointer to the open bcf stream
// @param format_id is th format key for retrieving genetic data from
//  bcf file
// @param y is the phenotypes
// @param x_reduced is the design matrix of the null / reduced model
// @param eig_transform is the N sample by N sample matrix L^{-1/2} Q^T
//  where L and Q are teh eigen values and vectors, respectively, of
//  the modeled phenotype covariance matrix.  
// @param func_gmat_update function for loading genetic data from a
//  bcfio::BcfRecord to an Eigen matrix.
template <typename T>
Rcpp::List run_stream_ctg_assoc_(bcfio::Bcf* bid,
        const char* format_id,
        const vecd_t& y,
        const matd_t& x_reduced,
        const matd_t& eig_transform,
        func_gload_t<T> func_gmat_update) {

    // Prepare variables and run OLS on reduced model.  
    idx_t nsamps = y.size();

    // transformed variables have suffix _tf
    vecd_t y_tf = eig_transform * y;

    idx_t p_reduced = x_reduced.cols();
    matd_t x_reduced_tf = eig_transform * x_reduced;

    // Allocate memory for error vector
    vecd_t yerr(nsamps);

    qr_t qr_reduced(nsamps, p_reduced);
    OlsResult ols_reduced = ols_sse_(x_reduced_tf, 
            y_tf, 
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

    matd_t gdata(nsamps, static_cast<idx_t>(kfeatures));
    matd_t xfull_tf(nsamps, x_reduced_tf.cols() + gdata.cols());

    MatrixBlock gblc { 0, x_reduced_tf.cols(), nsamps, gdata.cols() };

    xfull_tf.block(0, 0, nsamps, x_reduced_tf.cols()) = x_reduced_tf;

    qr_t qr_full(nsamps, xfull_tf.cols());

    // Prepare for reading records from bcf file
    bcfio::brec_t<T> brec = bcfio::BcfRecord<T>::init();
    if (brec == nullptr)
        Rcpp::stop(status_msg(Status::ErrBcfRecordInvalid));


    // Instantiate contig and position variables
    StatsTables<ContigFstatTable> stables {};
     
    OlsResult ols_full;
     
    status = bcfio::next_record<T>(bid, brec.get(), format_id);
    if (status != Status::Success)
        Rcpp::stop("Could not read bcf data");

    // To avoid contig lookups in StatsTables instance for each record
    // keep track of the current contig id and keep a pointer to the
    // ContigFstatTable that results are currently being stored.  When,
    // or if, the contig changes then update the current and previous
    // contig ids and get the associated pointer to the ContigFstatTable
    int32_t curr_ctg_rid = brec->rec->rid;
    int32_t prev_ctg_rid = curr_ctg_rid;

    ContigFstatTable* ctable = stables.get_table(bid, curr_ctg_rid);
    if (ctable == nullptr)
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
            ctable = stables.get_table(bid, curr_ctg_rid);
            if (ctable == nullptr)
                Rcpp::stop("this should not be possible");
        }

        // update design matrix of full model with genetic data
        status = func_gmat_update(gdata, brec.get());
        if (status != Status::Success)
            Rcpp::stop(status_msg(status));

        // transform genetic data and store in xfull design matrix
        xfull_tf.block(gblc.ridx, gblc.cidx, 
                    gblc.rsize, gblc.csize) = eig_transform * gdata;

        ols_full = ols_sse_(xfull_tf, y_tf, yerr, qr_full);
        
        ctable->update(calc_fstat(ols_reduced, ols_full));

        // status = curr_res->update(pos, ols_reduced, ols_full);

        prev_ctg_rid = curr_ctg_rid;

        status = bcfio::next_record<T>(bid, brec.get(), format_id);
        if (status != Status::Success)
            break;
    }
    
    if (status != Status::EndOfFile)
        Rcpp::stop(status_msg(Status::ErrParseBcf)); 

    return stables.to_r();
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

#endif
