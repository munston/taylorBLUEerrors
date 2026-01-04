{-# LANGUAGE ScopedTypeVariables #-}

module Correction 
    ( computeCorrectionMatrix
    , applyCorrection
    , TaylorCoeffs
    , Vector
    ) where

import MatrixInversion
import Taylor

type CorrectionMatrix = Matrix

computeCorrectionMatrix :: Int -> Int -> Double -> Maybe CorrectionMatrix
computeCorrectionMatrix fullLen reducedLen dt = do
    let indices = [0..fullLen-1]
        mH = vandermonde indices dt (fullLen-1)
        mK = vandermonde indices dt (reducedLen-1)
    let mKt = matTranspose mK
        mKtmK = matMul mKt mK
        lambda = 1e-10
        regularized = [[ mKtmK !! i !! j + (if i==j then lambda else 0)
                       | j <- [0..reducedLen-1]]
                       | i <- [0..reducedLen-1]]
    inv <- invertMatrix regularized
    let bNorm = matMul inv (matMul mKt mH)
    return bNorm

applyCorrection :: TaylorCoeffs -> TaylorCoeffs -> CorrectionMatrix -> TaylorCoeffs
applyCorrection reduced full bMatrix =
    zipWith (+) reduced correction
  where
    padded = reduced ++ replicate (length full - length reduced) 0
    resid  = zipWith (-) full padded
    correction = matVec bMatrix resid
