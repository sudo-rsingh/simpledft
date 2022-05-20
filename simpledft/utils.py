def diagprod(a, B):
    '''Efficiently calculate the expression Diag(a) * B.'''
    # Reshape a to a column vector
    a_col = a[:, None]
    return a_col * B
