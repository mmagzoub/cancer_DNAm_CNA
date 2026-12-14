import numpy as np
np.seterr(divide='ignore', invalid='ignore')

import nimfa

from cvxopt import solvers, base
solvers.options['show_progress'] = False

import scipy.optimize as sopt
import functools
import multiprocessing
from multiprocessing import Pool

from tqdm.notebook import tqdm

N_CORES = multiprocessing.cpu_count()

def init_h_random(data, K):
    H = np.random.random((K, data.shape[1]))     
    H /= H.sum(axis=0)
    
    return H

def init_h_nndsvd(data, K):
    nmf = nimfa.Nmf(data, rank=K, seed="nndsvd", initialize_only=True)
    fit = nmf()
    H = fit.coef()
    H /= H.sum(axis = 0)

    return H

def init_w_random(data, K):
    def random_k():
        return data[np.arange(0, data.shape[0], 1), 
                    np.random.randint(data.shape[1], size = (data.shape[0], ))]

    randoms = [random_k() for k in range(K)]
    return np.vstack(randoms).T

def update_h(W, data, K):
    def update_single_h(i):
        # optimize alpha using qp solver from cvxopt
        FA = base.matrix(np.float64(np.dot(-W.T, data[:,i])))
        al = solvers.qp(HA, FA, INQa, INQb, EQa, EQb)
        return np.array(al['x']).reshape((1, K))

    EQb = base.matrix(1.0, (1,1))
    # float64 required for cvxopt
    HA = base.matrix(np.float64(np.dot(W.T, W)))
    INQa = base.matrix(-np.eye(K))
    INQb = base.matrix(0.0, (K,1))
    EQa = base.matrix(1.0, (1,K))

    H = np.zeros((K, data.shape[1]))
    for i in range(data.shape[1]):
        H[:,i] = update_single_h(i) 
    
    H = np.maximum(np.zeros(H.shape), H)
    H /= H.sum(axis=0)
    
    return H


######################
# methylation regularization
######################

from scipy.optimize import nnls

def fit_CpG(i, HHt, HVt, fixed_W, K, alpha):
    HVt_i = HVt[:, i]
    fixed_w_i = fixed_W[i, :]
    bounds = tuple(zip(K*[0.0], K*[None]))
    
    def loss_lutsik(fit_w_i):
        # nmf_term = np.dot(np.dot(fit_w_i.T, HHt), fit_w_i) - 2 * np.dot(HVt_i.T, fit_w_i)
        nmf_term = np.dot(np.dot(fit_w_i.T, HHt), fit_w_i) - 2 * np.dot(HVt_i, fit_w_i)

        beta_w = fit_w_i / (fit_w_i + fixed_w_i)
        reg_term = np.dot(beta_w.T, (1 - beta_w))

        loss = nmf_term + alpha * reg_term 
        return loss
    
    def grad_lutsik(fit_w_i):
        nmf_term = 2 * np.dot(HHt, fit_w_i) - 2 * HVt_i

        reg_term = np.dot(
            np.dot(fixed_w_i.T, (fixed_w_i - fit_w_i)).T,
            1 / (fixed_w_i + fit_w_i)**3
        )

        grad =  nmf_term + alpha * reg_term
        return grad

    opt_result = sopt.minimize(
        loss_lutsik, np.ones((K,)) / 2, jac = grad_lutsik, 
        # method = 'SLSQP', bounds = bounds
        # method = 'L-BFGS-B', bounds = bounds
        method = 'TNC', bounds = bounds
    )

    return opt_result.x

import scipy.linalg as linalg
def update_w(H, fixed_W, V, K, alpha):
    # H = (linalg.qr(H, overwrite_a=False, mode='r', check_finite=False)[0])
    HHt = np.dot(H, H.T)
    HVt = np.dot(H, V.T)
    fit_W = np.zeros((V.shape[0], K))

    part_fit_CpG = functools.partial(fit_CpG, HHt = HHt, HVt = HVt, fixed_W = fixed_W, K = K, alpha = alpha)
    p = Pool(N_CORES - 1)
    fit_CpGs = list(p.map(part_fit_CpG, range(fit_W.shape[0])))
    p.close()
    
    for i, fit in zip(range(fit_W.shape[0]), fit_CpGs):
         fit_W[i, ] = fit
            
    return fit_W

def joint_factorization(H0, m_W0, m, u, K, alpha):
    # update u decomposition
    ########################
    u_W = update_w(H0, m_W0, u, K, alpha)
    u_H = update_h(u_W, u, K)

    # update m decomposition
    ########################
    m_W = update_w(u_H, u_W, m, K, alpha)
    m_H = update_h(m_W, m, K)

    return({'u': [u_W, u_H], 'm': [m_W, m_H]})

def fit_factorization(m, u, K, alpha, n_iters = 50, verbose = True):
    def loss(H, fit_W, fixed_W, V):
        HHt = np.dot(H, H.T)
        HVt = np.dot(H, V.T)
        nmf_term = np.dot(np.dot(fit_W, HHt).T, fit_W) - 2 * np.dot(HVt, fit_W)
        beta_w = fit_W / (fit_W + fixed_W)
        reg_term = np.dot(beta_w.T, (1 - beta_w))

        loss = nmf_term + alpha * reg_term 
        return loss
    
    cn = m + u
    beta = m / cn
    beta[np.isnan(beta)] = 0

    cn_err = np.inf
    beta_err = np.inf
    model_loss = -np.inf

    m_H = init_h_random(m, K)
    m_W = init_w_random(m, K)
    
    for i in tqdm(range(n_iters)):
        model = joint_factorization(m_H, m_W, m, u, K, alpha)
        u_W, u_H = model['u']
        m_W, m_H = model['m']
        
        model_loss_update = loss(u_H, m_W, u_W, m).sum() + loss(u_H, u_W, m_W, u).sum()
        model_delta = (model_loss - model_loss_update) / abs(model_loss)
        model_loss = model_loss_update
        
        cn_W = u_W + m_W
        beta_W = m_W / cn_W
        beta_W[np.isnan(beta_W)] = 0
        
        beta_err_update = np.mean(np.power(beta - np.dot(beta_W, u_H), 2).flatten())
        cn_err_update = np.mean(np.power(cn - np.dot(cn_W, u_H), 2).flatten())
        cn_err, beta_err = beta_err_update, cn_err_update
        
        if(verbose):
            print(i+1)
            print('Model Loss: {}'.format(model_loss))
            print('Model Loss delta: {}'.format(model_delta))
            print('Mean Squared Error Beta: {}'.format(beta_err))
            print('Mean Squared Error CN: {}'.format(cn_err))

            
    return([u_H, u_W, m_W])

######################
# standard 
######################

def update_w_standard(H, data, K):
    W = np.zeros((data.shape[0], K))
    for i in range(data.shape[0]):
        W[i,:] =  nnls(H.T, data[i,:].T)[0]
        
    return W

def joint_factorization_standard(H0, m, u, K):
    # update u decomposition
    ########################
    u_W = update_w_standard(H0, u, K)
    u_H = update_h(u_W, u, K)

    # update m decomposition
    ########################
    m_W = update_w_standard(u_H, m, K)
    m_H = update_h(m_W, m, K)

    return({'u': [u_W, u_H], 'm': [m_W, m_H]})

def fit_factorization_standard(m, u, K, n_iters = 50, verbose = True):
    cn = m + u
    beta = m / cn
    beta[np.isnan(beta)] = 0

    m_H = init_h_random(m, K)
    m_W = init_w_random(m, K)
    
    for i in tqdm(range(n_iters)):
        model = joint_factorization_standard(m_H, m, u, K)
        u_W, u_H = model['u']
        m_W, m_H = model['m']
    
        cn_W = u_W + m_W
        beta_W = m_W / cn_W
        beta_W[np.isnan(beta_W)] = 0
        
        beta_err = np.mean(np.power(beta - np.dot(beta_W, u_H), 2).flatten())
        cn_err = np.mean(np.power(cn - np.dot(cn_W, u_H), 2).flatten())
        
        if(verbose):
            print(i+1)
            print('Mean Squared Error Beta: {}'.format(beta_err))
            print('Mean Squared Error CN: {}'.format(cn_err))

    return([u_H, u_W, m_W])
