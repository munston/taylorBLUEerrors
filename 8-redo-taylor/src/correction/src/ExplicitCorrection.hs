{-# LANGUAGE ScopedTypeVariables #-}

module ExplicitCorrection
  ( buildForwardEmbedding
  , buildInverseEmbedding
  , correctReducedExplicit
  ) where

import Taylor (vandermonde)
import MatrixInversion (Matrix, Vector, matVec, matMul,pinv, matTranspose, invertMatrix)

-- ============================================================================
-- Type synonyms for clarity
-- ============================================================================
type ForwardEmbedding  = Matrix
type InverseEmbedding  = Matrix

-- ============================================================================
-- Forward and Inverse Embeddings
-- ============================================================================
-- Forward: map reduced coefficients to full coefficient space
buildForwardEmbedding :: [Double] -> Int -> Int -> ForwardEmbedding
buildForwardEmbedding buffer k n =
  let
    indices = [0 .. length buffer - 1]  -- Int indices for Vandermonde
    dt = 1.0
    mK = vandermonde indices dt k       -- T × (k+1)
    mN = vandermonde indices dt n       -- T × (n+1)
    mNinv = pinv mN                     -- (n+1) × T
  in
    matMul mNinv mK                     -- (n+1) × (k+1)

-- Inverse: project residuals back to reduced space
buildInverseEmbedding :: ForwardEmbedding -> InverseEmbedding
buildInverseEmbedding h = pinv h       -- (k+1) × (n+1)

-- ============================================================================
-- Apply explicit correction to reduced coefficients
-- ============================================================================
correctReducedExplicit
  :: ForwardEmbedding   -- H
  -> InverseEmbedding   -- H⁺
  -> Vector             -- reduced coefficients
  -> Vector             -- full coefficients
  -> Vector             -- corrected reduced coefficients
correctReducedExplicit h hInv cK cFull =
  let
    -- Embed reduced coefficients into full space
    cKfull = matVec h cK
    -- Compute residual (difference from full coefficients)
    resid  = zipWith (-) cFull cKfull
    -- Project residual back into reduced space
    delta  = matVec hInv resid
  in
    zipWith (+) cK delta
