#ifndef MATRIX_H
#define MATRIX_H

#include <RcppEigen.h>

typedef Eigen::Index idx_t;
typedef Eigen::VectorXd vecd_t;
typedef Eigen::MatrixXd matd_t;

typedef Eigen::Map<matd_t> mapmat_t;
typedef Eigen::Map<vecd_t> mapvec_t;

typedef Eigen::ColPivHouseholderQR<matd_t> qr_t ;
typedef Eigen::SelfAdjointEigenSolver<matd_t> symm_eigen_t;
// typedef Eigen::JacobiSVD<matd_t>

#endif
