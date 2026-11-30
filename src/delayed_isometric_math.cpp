#include "Rtatami.h"
#include "Rcpp.h"
#include "tatami/tatami.hpp"
#include "Rmath.h"

#include <memory>
#include <string>
#include <stdexcept>

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_log(SEXP raw_input, double base) {
    Rtatami::BoundNumericPointer input(raw_input);
    auto output = Rtatami::new_BoundNumericMatrix();
    if (base == 2) {
        output->ptr.reset(
            new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(
                input->ptr,
                std::make_shared<tatami::DelayedUnaryIsometricLog2Helper<Rtatami::Value, Rtatami::Value, Rtatami::Index> >()
            )
        );
    } else if (base == 10) {
        output->ptr.reset(
            new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(
                input->ptr,
                std::make_shared<tatami::DelayedUnaryIsometricLog10Helper<Rtatami::Value, Rtatami::Value, Rtatami::Index> >()
            )
        );
    } else {
        output->ptr.reset(
            new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(
                input->ptr,
                std::make_shared<tatami::DelayedUnaryIsometricCustomLogHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double> >(base)
            )
        );
    }
    output->original = input->original; // copying the reference to propagate GC protection.
    return output;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_unary_math(SEXP raw_input, const std::string& op) {
    Rtatami::BoundNumericPointer input(raw_input);
    auto iptr = input->ptr;

    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (op == "abs") {
        opptr.reset(new tatami::DelayedUnaryIsometricAbsHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "sign") {
        opptr.reset(new tatami::DelayedUnaryIsometricSignHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "sqrt") {
        opptr.reset(new tatami::DelayedUnaryIsometricSqrtHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "floor") {
        opptr.reset(new tatami::DelayedUnaryIsometricFloorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "ceiling") {
        opptr.reset(new tatami::DelayedUnaryIsometricCeilingHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "trunc") {
        opptr.reset(new tatami::DelayedUnaryIsometricTruncHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "exp") {
        opptr.reset(new tatami::DelayedUnaryIsometricExpHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "expm1") {
        opptr.reset(new tatami::DelayedUnaryIsometricExpm1Helper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "log1p") {
        opptr.reset(new tatami::DelayedUnaryIsometricLog1pHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "cos") {
        opptr.reset(new tatami::DelayedUnaryIsometricCosHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "sin") {
        opptr.reset(new tatami::DelayedUnaryIsometricSinHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "tan") {
        opptr.reset(new tatami::DelayedUnaryIsometricTanHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "cospi" || op == "sinpi" || op == "tanpi") {
        auto tmp_ptr = std::make_shared<tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index> >(
            std::move(iptr),
            std::make_shared<tatami::DelayedUnaryIsometricMultiplyScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double> >(M_PI)
        );
        iptr = std::move(tmp_ptr);
        if (op == "cospi") {
            opptr.reset(new tatami::DelayedUnaryIsometricCosHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
        } else if (op == "sinpi") {
            opptr.reset(new tatami::DelayedUnaryIsometricSinHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
        } else {
            opptr.reset(new tatami::DelayedUnaryIsometricTanHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
        }
    } else if (op == "acos") {
        opptr.reset(new tatami::DelayedUnaryIsometricAcosHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "asin") {
        opptr.reset(new tatami::DelayedUnaryIsometricAsinHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "atan") {
        opptr.reset(new tatami::DelayedUnaryIsometricAtanHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "cosh") {
        opptr.reset(new tatami::DelayedUnaryIsometricCoshHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "sinh") {
        opptr.reset(new tatami::DelayedUnaryIsometricSinhHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "tanh") {
        opptr.reset(new tatami::DelayedUnaryIsometricTanhHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "acosh") {
        opptr.reset(new tatami::DelayedUnaryIsometricAcoshHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "asinh") {
        opptr.reset(new tatami::DelayedUnaryIsometricAsinhHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "atanh") {
        opptr.reset(new tatami::DelayedUnaryIsometricAtanhHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "lgamma") {
        opptr.reset(new tatami::DelayedUnaryIsometricLgammaHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else if (op == "gamma") {
        opptr.reset(new tatami::DelayedUnaryIsometricGammaHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>());
    } else {
        return(R_NilValue);
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(std::move(iptr), std::move(opptr)));
    output->original = input->original; // copying the reference to propagate GC protection.
    return output;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_round(SEXP raw_input) {
    Rtatami::BoundNumericPointer input(raw_input);
    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(
        new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(
            input->ptr,
            std::make_shared<tatami::DelayedUnaryIsometricRoundHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> >()
        )
    );
    output->original = input->original; // copying the reference to propagate GC protection.
    return output;
}
