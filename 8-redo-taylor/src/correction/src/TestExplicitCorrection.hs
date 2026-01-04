module TestExplicitCorrection where

import Taylor
import Correction
import ExplicitCorrection
import MatrixInversion

import Control.Monad (when)
import System.Exit (exitFailure)

-- L2 error between two vectors
l2Error :: Vector -> Vector -> Double
l2Error xs ys = sqrt $ sum $ zipWith (\a b -> (a - b) ^ 2) xs ys

-- Evaluate a Taylor series at a point
evalTaylor :: TaylorCoeffs -> Double -> Double
evalTaylor coeffs t = sum [c * t^^i / factorial i | (i,c) <- zip [0..] coeffs]

-- Fit Taylor series coefficients via least squares (normal equations)
fitTaylor :: Int -> [Double] -> [Double] -> TaylorCoeffs
fitTaylor order times values =
    case invertMatrix (matMul mt m) of
        Just inv -> matVec inv (matVec mt values)
        Nothing  -> error "Singular matrix in fitTaylor"
  where
    indices = map (\t -> round (t * 1000)) times
    dt = head (drop 1 times) - head times
    m  = vandermonde indices dt order
    mt = matTranspose m

-- Run one test scenario and return L2 errors
runTest :: String -> [Double] -> Double -> Int -> Int -> [Double] -> IO ()
runTest name times dt k n dataVals = do
  putStrLn $ "\n=== Test: " ++ name ++ " ==="

  let reducedCoeffs = fitTaylor k times dataVals
      fullCoeffs    = fitTaylor n times dataVals

      implicitCorrected =
        applyCorrection reducedCoeffs fullCoeffs
                        (case computeCorrectionMatrix (length times) (CVConfig 1 dt) of
                            Just m -> m
                            Nothing -> error "computeCorrectionMatrix failed")

      h    = buildForwardEmbedding times k n
      hInv = buildInverseEmbedding h
      explicitCorrected =
        correctReducedExplicit h hInv reducedCoeffs fullCoeffs

      testTimes = [maximum times + dt, maximum times + 2*dt .. maximum times + 5*dt]
      truthEval     = map (evalTaylor fullCoeffs) testTimes
      implicitEval  = map (evalTaylor implicitCorrected) testTimes
      explicitEval  = map (evalTaylor explicitCorrected) testTimes

      errImplicit = l2Error truthEval implicitEval
      errExplicit = l2Error truthEval explicitEval

  putStrLn $ "Implicit BLUE error: " ++ show errImplicit
  putStrLn $ "Explicit BLUE error: " ++ show errExplicit
  when (errExplicit > errImplicit * 1.0001) $ do
    putStrLn "FAIL: Explicit correction is worse than implicit."
    exitFailure
  putStrLn "PASS: Explicit correction is equal or better."

main :: IO ()
main = do
  let dt1 = 0.1
      times1 = [0.0, dt1 .. 5.0]
      -- Simple polynomial
      coeffsPoly = [1.0, -0.3, 0.2, -0.05, 0.01]
      dataPoly = map (\t -> sum [c * t^^i / factorial i | (i,c) <- zip [0..] coeffsPoly]) times1

      -- Trigonometric signal
      dt2 = 0.05
      times2 = [0.0, dt2 .. 3.0]
      dataTrig = map (\t -> sin t + 0.5 * cos (2*t)) times2

      -- Piecewise linear + quadratic
      dt3 = 0.2
      times3 = [0.0, dt3 .. 6.0]
      dataPiecewise = map (\t -> if t < 3 then t + 0.1*t^2 else 2*t - 0.05*t^2) times3

  -- Run tests with varying reduced/full orders
  runTest "Polynomial deg4" times1 dt1 2 4 dataPoly
  runTest "Trig sin+cos" times2 dt2 3 5 dataTrig
  runTest "Piecewise linear+quad" times3 dt3 4 6 dataPiecewise

  putStrLn "\nAll tests completed successfully."
