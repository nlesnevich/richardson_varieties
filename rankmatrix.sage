#creates a root subgroup generator. ie. nxn identity matrix with a random number in the (i,j) entry.  
#Range of random numbers go between "low" and "high"
def IE_random(n, i, j, low=1, high=250):
    M = identity_matrix(ZZ, n)
    M[i-1, j-1] = randint(low, high)
    return M

#multiplies root subgroups from a list of pairs [[i_1,j_2],...,[i_k,j_k]].  Matrix size is n.
def root_matrix_product(n,List):
    M=identity_matrix(ZZ, n)
    for p in List:
        M=M*IE_random(n,p[0],p[1])
    return(M)

#multiplies root subgroups from a list of pairs [[i_1,j_2],...,[i_k,j_k]] and 
#then multiplies by the permutation matrix of "perm"
def root_matrix_product_perm(perm,List):
    n=len(perm)
    M=identity_matrix(ZZ, n)
    PP=Permutation(perm).to_matrix()  
    for p in List:
        M=M*IE_random(n,p[0],p[1])
    return(M*PP)

#computes rank matrix of A from the SE corner.  This is used to compute upper Borel orbits.
def rank_matrix_upper(A):
    m, n = A.nrows(), A.ncols()
    R = matrix(ZZ, m, n)    
    for i in range(m):
        for j in range(n):
            #sub = A.submatrix(0, 0, i+1, j+1)
            sub = A.submatrix(i, 0, m-i, j+1)
            R[i, j] = sub.rank()            
    return R

#computes rank matrix of A from the NE corner.  This is used to compute lower (opposite) Borel orbits.
def rank_matrix_lower(A):
    m, n = A.nrows(), A.ncols()
    R = matrix(ZZ, m, n)    
    for i in range(m):
        for j in range(n):
            sub = A.submatrix(0, 0, i+1, j+1)
            #sub = A.submatrix(i, 0, m-i, j+1)
            R[i, j] = sub.rank()            
    return R

#converts rank matrix to a permutation.  Rank matrix must be a NE corner matrix.
def rank_to_permutation_matrix(R):
    n = R.nrows()
    P = zero_matrix(ZZ, n, n)
    
    for i in range(n):
        for j in range(n):
            r   = R[i,j]
            r1  = R[i-1,j] if i > 0 else 0
            r2  = R[i,j-1] if j > 0 else 0
            r3  = R[i-1,j-1] if (i > 0 and j > 0) else 0            
            P[i,j] = r - r1 - r2 + r3
    return P

#returns the matrix of the permutation whose B-orbit closure contains the product of root subgroup-orbit of "perm"
def upper_Borel_orbit(perm,List):
    n=len(perm)
    A=root_matrix_product_perm(perm,List)
    R=rank_matrix_upper(A)
    RR=identity_matrix(ZZ, n)[:, ::-1]*R
    P=rank_to_permutation_matrix(RR)
    PP=identity_matrix(ZZ, n)[:, ::-1]*P
    return(PP)

#returns the matrix of the permutation whose B-opposite-orbit closure contains the product of root subgroup-orbit of "perm"
def lower_Borel_orbit(perm,List):
    n=len(perm)
    A=root_matrix_product_perm(perm,List)
    R=rank_matrix_lower(A)
    P=rank_to_permutation_matrix(R)
    return(P)

#returns the one-line notation of a permuation matrix 
def permutation_from_matrix(M):
    return Permutation([list(M.row(i)).index(1)+1 for i in range(M.nrows())])

#returns the Bruhat interval the contains product of root subgroup-orbit of "perm"
def Borel_min_max(perm,List):
    MU=upper_Borel_orbit(perm,List)
    ML=lower_Borel_orbit(perm,List)
    return([permutation_from_matrix(ML), permutation_from_matrix(MU)])    

#Given a list, returns all lists which are permutations of the list.
def list_shuffles(List):
    P = Permutations(len(List))
    L=[]
    for p in P:
        shuffled = [List[i-1] for i in p]
        L.append(shuffled)
    return(L) 