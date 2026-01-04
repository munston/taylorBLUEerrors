{-# LANGUAGE ScopedTypeVariables #-}

module ExplicitCorrection
    ( buildForwardEmbedding
    , buildInverseEmbedding
    , correctReducedExplicit
    , TaylorCoeffs
    , Vector
    ) where

import MatrixInversion
import Taylor
import Correction

buildForwardEmbedding :: [Double] -> Int -> Int -> Matrix
buildForwardEmbedding timeGrid k n =
    let indices = [0..length timeGrid - 1]
        mK = vandermonde indices 1.0 (k-1)
        mN = vandermonde indices 1.0 (n-1)
    in matMul (pinv mN) mK

buildInverseEmbedding :: Matrix -> Matrix
buildInverseEmbedding h = pinv h

correctReducedExplicit :: Matrix -> Matrix -> Vector -> Vector -> Vector
correctReducedExplicit h hInv cK cFull =
    let cKfull = matVec h cK
        resid  = zipWith (-) cFull cKfull
        delta  = matVec hInv resid
    in zipWith (+) cK delta
