# A number has enough of the univariate interface to pass as a delay, so
# refuse it up front with a pointer to `Dirac` for a fixed delay.
function _check_delay(x::Real, name::AbstractString)
    throw(
        ArgumentError(
            "$name must be a distribution, not the number $x; for a fixed " *
                "delay use `Dirac($x)`"
        )
    )
end
_check_delay(x, name::AbstractString) = nothing
