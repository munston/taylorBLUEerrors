{-# LANGUAGE ScopedTypeVariables #-}

module TaylorLinearEmbedding
  ( buildForwardEmbedding
  , buildInverseEmbedding
  , embedReduced
  , projectResidual
  ) where

import Taylor (vandermonde)
import MatrixInversion (Matrix, Vector, matMul,matVec,pinv, matTranspose, invertMatrix)

-- ============================================================================
-- Forward and Inverse Linear Embeddings
-- ============================================================================

-- Forward embedding: maps reduced coefficients (order k) to full coefficients (order n)
-- Uses dt = 1.0 for unit spacing
buildForwardEmbedding :: [Double] -> Int -> Int -> Matrix
buildForwardEmbedding buffer k n =
  let
    indices = [0 .. length buffer - 1]  -- Int indices for Vandermonde
    dt = 1.0
    mK = vandermonde indices dt k       -- T × (k+1)
    mN = vandermonde indices dt n       -- T × (n+1)
    mNinv = pinv mN                     -- (n+1) × T
  in
    matMul mNinv mK                     -- (n+1) × (k+1)

-- Inverse embedding: projects residuals from full space back to reduced space
buildInverseEmbedding :: Matrix -> Matrix
buildInverseEmbedding h = pinv h       -- (k+1) × (n+1)

-- ============================================================================
-- Vector Operations Using Embeddings
-- ============================================================================

-- Embed reduced coefficients into full coefficient space
embedReduced :: Matrix -> Vector -> Vector
embedReduced h cK = matVec h cK

-- Project residuals from full space back into reduced space
projectResidual :: Matrix -> Vector -> Vector
projectResidual hInv r = matVec hInv r
