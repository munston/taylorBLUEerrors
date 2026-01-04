{-# LANGUAGE ScopedTypeVariables #-}

module Taylor 
    ( TaylorCoeffs
    , TaylorTower
    , buildTaylorTower
    , unrollTaylorTower
    , unrollTaylorTowerWithPadding
    , vandermonde
    , factorial
    , matVec
    , computeTaylorCoeffs
    ) where

import MatrixInversion (Matrix, Vector, matVec, matTranspose, matMul, invertMatrix)

-- Types
type TaylorCoeffs = [Double]
type TaylorTower  = [[Double]]

-- ============================================================================
-- Taylor Tower Operations
-- ============================================================================

-- Build Taylor tower via repeated finite differences
buildTaylorTower :: [Double] -> TaylorTower
buildTaylorTower xs = buildTower (reverse xs) []
  where
    buildTower [] tower = reverse tower
    buildTower [x] tower = reverse ([x] : tower)
    buildTower xs tower = buildTower diffs (xs : tower)
      where diffs = zipWith (-) xs (tail xs)

-- Unroll Taylor tower (no padding)
unrollTaylorTower :: TaylorTower -> [Double]
unrollTaylorTower tower = unrollTaylorTowerWithPadding tower 0

-- Unroll Taylor tower with optional zero-padding for prediction
unrollTaylorTowerWithPadding :: TaylorTower -> Int -> [Double]
unrollTaylorTowerWithPadding [] _ = []
unrollTaylorTowerWithPadding tower nPred =
    let lastElems = map last tower
        padded    = lastElems ++ replicate nPred 0
    in unrollIter padded []
  where
    unrollIter [x] acc = reverse (x : acc)
    unrollIter xs acc  = let next = zipWith (+) xs (tail xs)
                         in unrollIter next (head xs : acc)
    unrollIter [] acc  = reverse acc

-- ============================================================================
-- Utilities
-- ============================================================================

factorial :: Int -> Double
factorial 0 = 1
factorial n = fromIntegral n * factorial (n - 1)

-- ============================================================================
-- Vandermonde matrix (for polynomial/Taylor coefficient fitting)
-- ============================================================================

vandermonde :: [Int] -> Double -> Int -> Matrix
vandermonde indices dt order =
    [[ (fromIntegral i * dt)^j / factorial j | j <- [0..order]] | i <- indices]

-- ============================================================================
-- Compute Taylor coefficients (BLUE / least-squares)
-- ============================================================================

computeTaylorCoeffs :: [Double] -> Double -> Int -> Maybe TaylorCoeffs
computeTaylorCoeffs historyValues dt order = do
    let n = length historyValues
        indices = [0..n-1]
        m = vandermonde indices dt order
        mt = matTranspose m
        mtm = matMul mt m
    mtmInv <- invertMatrix mtm
    let mtb = matVec mt historyValues
        coeffs = matVec mtmInv mtb
    return coeffs
