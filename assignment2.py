A = [
    [4, 1, 1],
    [1, 5, 1],
    [1, 1, 6]
]

b = [9, 14, 21]

# Cramer's method

def det(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
          - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
          + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))

def cramer(A, b):
    D = det(A)

    Ax = [[b[0],A[0][1],A[0][2]],
          [b[1],A[1][1],A[1][2]],
          [b[2],A[2][1],A[2][2]]]

    Ay = [[A[0][0],b[0],A[0][2]],
          [A[1][0],b[1],A[1][2]],
          [A[2][0],b[2],A[2][2]]]

    Az = [[A[0][0],A[0][1],b[0]],
          [A[1][0],A[1][1],b[1]],
          [A[2][0],A[2][1],b[2]]]

    return det(Ax)//D, det(Ay)//D, det(Az)//D

# Gaussian method

def gaussian(A, b):
    M = [A[i] + [b[i]] for i in range(3)]

    for i in range(3):
        for j in range(i+1,3):
            k = M[j][i] / M[i][i]
            for m in range(4):
                M[j][m] -= k * M[i][m]

    x = [0,0,0]
    for i in range(2,-1,-1):
        s = sum(M[i][j]*x[j] for j in range(i+1,3))
        x[i] = (M[i][3]-s)/M[i][i]

    return x

# Gauss–Jordan method

def gauss_jordan(A, b):
    M = [A[i] + [b[i]] for i in range(3)]

    for i in range(3):
        k = M[i][i]
        for j in range(4):
            M[i][j] /= k
        for r in range(3):
            if r != i:
                k = M[r][i]
                for j in range(4):
                    M[r][j] -= k * M[i][j]

    return [M[i][3] for i in range(3)]

# Jacobi method

def jacobi(A, b):
    x = [0,0,0]

    for _ in range(20):
        x_new = [0,0,0]
        for i in range(3):
            s = sum(A[i][j]*x[j] for j in range(3) if j != i)
            x_new[i] = (b[i]-s)/A[i][i]
        x = x_new

    return x

# Gauss–Seidel method

def gauss_seidel(A, b):
    x = [0,0,0]

    for _ in range(20):
        for i in range(3):
            s = sum(A[i][j]*x[j] for j in range(3) if j != i)
            x[i] = (b[i]-s)/A[i][i]

    return x

# Relaxation method

def relaxation(A, b, w=1.1):
    x = [0,0,0]

    for _ in range(20):
        for i in range(3):
            s = sum(A[i][j]*x[j] for j in range(3) if j != i)
            x[i] = (1-w)*x[i] + w*(b[i]-s)/A[i][i]

    return x


print("Cramer:", cramer(A,b))
print("Gaussian:", gaussian(A,b))
print("Gauss-Jordan:", gauss_jordan(A,b))
print("Jacobi:", jacobi(A,b))
print("Gauss-Seidel:", gauss_seidel(A,b))
print("Relaxation:", relaxation(A,b))