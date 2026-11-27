"""Independent candidate: mean rank CONTRIBUTION per positive-expression tie group.

Not legacy-equivalent in the presence of ties. Not an implementation of official UCell.
Never imports or edits the historic scorer. CSR/CSC/COO and small dense arrays supported.
"""
import math
import numpy as np
import scipy.sparse as sp

ALGORITHM_ID='TAM_positive_tie_group_mean_contribution_rank1500_candidate_v1'

def canonical_positive_copy(X):
    """Validate BEFORE coalescing; sum duplicate coordinates in deterministic value order.

    Sorting coordinates here normalises a mathematical matrix, NOT the ranks of tied genes.
    Duplicate floating-point values are combined by sorted math.fsum rather than an
    input-order-dependent sparse conversion. The caller's matrix is never modified.
    """
    if sp.issparse(X):
        if X.format not in ['csr','csc','coo']:raise TypeError('Supported sparse formats: CSR, CSC, COO')
        source_format=X.format;raw=np.asarray(X.data)
        if raw.dtype.kind not in 'biuf' or (raw.dtype.kind=='f' and raw.dtype.itemsize>8):raise TypeError('Expected real numeric data representable as float64')
        if not np.isfinite(raw).all():raise ValueError('Nonfinite expression is not allowed')
        if (raw<0).any():raise ValueError('Negative expression is not allowed, including before duplicate coalescing')
        if raw.dtype.kind in 'iu' and raw.size and raw.max()>2**53:raise ValueError('Integer expression exceeds exact float64 representation')
        copy=X.copy()
        if source_format in ['csr','csc']:copy.check_format(full_check=True)
        coo=copy.tocoo(copy=True);shape=coo.shape
        rows=np.asarray(coo.row,dtype=np.int64);cols=np.asarray(coo.col,dtype=np.int64);data=np.asarray(coo.data,dtype=np.float64)
    else:
        a=np.asarray(X)
        if a.ndim!=2 or a.dtype.kind not in 'biuf' or (a.dtype.kind=='f' and a.dtype.itemsize>8):raise TypeError('Expected a two-dimensional real matrix')
        if not np.isfinite(a).all() or (a<0).any():raise ValueError('Negative/nonfinite expression is not allowed')
        if a.dtype.kind in 'iu' and a.size and a.max()>2**53:raise ValueError('Integer expression exceeds exact float64 representation')
        rows,cols=np.nonzero(a);data=a[rows,cols].astype(np.float64,copy=True);shape=a.shape;source_format='dense'
    if len(shape)!=2:raise ValueError('Expected two matrix dimensions')
    if len(data) and ((rows<0).any() or (cols<0).any() or (rows>=shape[0]).any() or (cols>=shape[1]).any()):raise ValueError('Sparse coordinate out of bounds')
    initial=len(data);zeros=int((data==0).sum())
    if initial:
        order=np.lexsort((data,cols,rows));rows=rows[order];cols=cols[order];data=data[order]
        starts=np.flatnonzero(np.r_[True,(rows[1:]!=rows[:-1])|(cols[1:]!=cols[:-1])]);ends=np.r_[starts[1:],initial]
        values=data[starts].copy()
        for g in np.flatnonzero(ends-starts>1):values[g]=math.fsum(data[starts[g]:ends[g]].tolist())
        if not np.isfinite(values).all():raise ValueError('Duplicate coordinate sum overflows')
        duplicate_entries=initial-len(starts);positive=values>0
        out=sp.csr_matrix((values[positive],(rows[starts][positive],cols[starts][positive])),shape=shape)
    else:out=sp.csr_matrix(shape,dtype=np.float64);duplicate_entries=0
    out.sort_indices()
    return out,dict(source_format=source_format,input_stored_entries=initial,explicit_zero_entries_removed=zeros,
        duplicate_entries_coalesced=int(duplicate_entries),output_positive_entries=int(out.nnz),
        duplicate_rule='SORT_COORDINATE_VALUES_THEN_MATH_FSUM',negative_rule='REJECT_BEFORE_COALESCING',
        nonfinite_rule='REJECT_BEFORE_COALESCING',copy_only=True)

def tie_group_weights(values,max_rank=1500):
    """Weights aligned to positive values; positions outside the window enter the mean as 0."""
    if max_rank!=1500:raise ValueError('Frozen candidate contract requires max_rank=1500')
    unique,inverse,counts=np.unique(values,return_inverse=True,return_counts=True)
    descending=counts[::-1].astype(np.int64);end=np.cumsum(descending);start=end-descending+1
    visible_end=np.minimum(end,max_rank);n_visible=np.maximum(0,visible_end-start+1)
    numerator=n_visible*(2*(max_rank+1)-start-visible_end)
    weights=np.zeros(len(descending),np.float64);active=n_visible>0
    weights[active]=numerator[active]/(2.0*max_rank*descending[active])
    return weights[::-1][inverse]

def score_tam_tieaware(X,signatures,max_rank=1500,return_diagnostics=False):
    """Return float32 scores, keeping the legacy output dtype and fixed signature denominators."""
    if max_rank!=1500:raise ValueError('Frozen candidate contract requires max_rank=1500')
    if not signatures:raise ValueError('Empty signature catalogue')
    x,stats=canonical_positive_copy(X);names=list(signatures);prepared={}
    for name,genes in signatures.items():
        raw=np.asarray(genes)
        if raw.ndim!=1 or not len(raw) or raw.dtype.kind not in 'iu':raise ValueError('Nonempty integer signature indices required')
        g=raw.astype(np.int64,copy=True)
        if (g<0).any() or (g>=x.shape[1]).any() or len(set(g.tolist()))!=len(g):raise ValueError('Missing, duplicate or out-of-background signature index')
        prepared[name]=g
    scores=np.zeros((x.shape[0],len(names)),np.float32);detected=np.zeros(scores.shape,np.int32);depth=np.diff(x.indptr).astype(np.int32)
    for i in range(x.shape[0]):
        a,b=x.indptr[i:i+2];idx=x.indices[a:b];values=x.data[a:b]
        if not len(idx):continue
        weights=tie_group_weights(values,max_rank)
        for j,name in enumerate(names):
            g=prepared[name];pos=np.searchsorted(idx,g);valid=pos<len(idx)
            good=np.flatnonzero(valid);valid[good]&=idx[pos[good]]==g[good]
            found=weights[pos[valid]];detected[i,j]=int(valid.sum())
            # Sorted fsum makes even signature-list permutations independent of addition order.
            scores[i,j]=math.fsum(sorted(found.tolist()))/len(g)
    if not np.isfinite(scores).all() or (scores<0).any() or (scores>1).any():raise ArithmeticError('Candidate score outside [0,1]')
    return (scores,detected,depth,stats) if return_diagnostics else scores
