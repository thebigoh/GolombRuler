#=
Compute G_{-}(γ, k): the smallest N such that there exists a set 
A[1]=0 < A[2] < ... < A[k]=N where no positive difference appears more than γ times.

This is related to B_h sequences (generalized Sidon sets).
=#

using Combinatorics

"""
    is_valid(A::Vector{Int}, γ::Int) -> Bool

Check if a set A is valid for parameter γ.
A set is valid if no positive difference A[i]-A[j] (j < i) appears more than γ times.
"""
function is_valid(A::Vector{Int}, γ::Int)
    k = length(A)
    diff_count = Dict{Int, Int}()
    for i in 2:k
        for j in 1:i-1
            d = A[i] - A[j]
            diff_count[d] = get(diff_count, d, 0) + 1
            if diff_count[d] > γ
                return false
            end
        end
    end
    return true
end

"""
    get_differences(A::Vector{Int}) -> Dict{Int, Int}

Get all differences and their counts for a set A.
Returns a dictionary mapping each difference to its multiplicity.
"""
function get_differences(A::Vector{Int})
    k = length(A)
    diff_count = Dict{Int, Int}()
    for i in 2:k
        for j in 1:i-1
            d = A[i] - A[j]
            diff_count[d] = get(diff_count, d, 0) + 1
        end
    end
    return diff_count
end

"""
    G_minus(γ::Int, k::Int; max_N::Int=500) -> Tuple{Int, Vector{Int}}

Compute G_{-}(γ, k): the smallest N such that there exists a set 
A[1]=0 < A[2] < ... < A[k]=N where no difference appears more than γ times.

Returns (N, witness_set).
"""
function G_minus(γ::Int, k::Int; max_N::Int=500)
    # Special case: k=1 means just A=[0]
    if k == 1
        return 0, [0]
    end
    
    # Special case: k=2 means A=[0, N], only one difference N
    if k == 2
        return 1, [0, 1]
    end
    
    # General case: search for minimum N
    for N in (k-1):max_N
        # We need to choose k-2 elements from {1, 2, ..., N-1}
        # to form the middle of our set [0, ..., N]
        if N - 1 < k - 2
            continue
        end
        
        for middle in combinations(1:N-1, k-2)
            A = vcat([0], collect(middle), [N])
            if is_valid(A, γ)
                return N, A
            end
        end
    end
    
    return -1, Int[]  # Not found within max_N
end

"""
Main computation: compute G_{-}(2, k) for k = 1 to 10
"""
function main()
    println("Computing G_{-}(2, k) for k = 1 to 10")
    println("="^70)
    
    results = Tuple{Int, Int, Vector{Int}}[]
    
    for k in 1:10
        N, A = G_minus(2, k; max_N=500)
        
        if N >= 0
            diffs = get_differences(A)
            max_mult = isempty(diffs) ? 0 : maximum(values(diffs))
            
            println("\nG_{-}(2, $k) = $N")
            println("  Witness set A = $A")
            sorted_diffs = sort(collect(diffs), by=x->x[1])
            println("  Differences (d => count): ", sorted_diffs)
            println("  Max multiplicity: $max_mult")
            println("  Number of differences: $(sum(values(diffs))) = $k*$(k-1)/2 = $(k*(k-1)÷2)")
            
            push!(results, (k, N, A))
        else
            println("\nG_{-}(2, $k) = NOT FOUND (increase max_N)")
        end
    end
    
    # Summary table
    println("\n" * "="^70)
    println("SUMMARY TABLE")
    println("="^70)
    println("k    G_-(2,k)   Witness Set A")
    println("-"^70)
    for (k, N, A) in results
        println("$(lpad(k, 2))   $(lpad(N, 3))        $A")
    end
    
    return results
end

# Run if executed as script
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
