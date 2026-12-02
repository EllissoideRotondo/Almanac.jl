# `@apart` for the test groups: a block that is compiled on its own.
#
# The body of a group is one function that Julia compiles before the first test runs.
# With `@apart` before a `@testset`, that test set compiles when the run reaches it.

"""
    @apart expr

Evaluate `expr` in a function of its own that is called through `Base.invokelatest`, so
that the compiler does not compile `expr` together with the code around it. The value
is the value of `expr`. A local variable of the enclosing scope that `expr` assigns is
shared with it, as in a closure. Do not use it around `return`, `break` or `continue`
that belong to the enclosing code.
"""
macro apart(ex)
    return :(Base.invokelatest(() -> $(esc(ex))))
end
