{-# LANGUAGE ScopedTypeVariables #-}

module TestCorrection where

import Correction (computeCorrectionMatrix, applyCorrection)
import Taylor (TaylorCoeffs, buildTaylorTower, unrollTaylorTowerWithPadding)
import MatrixInversion (Vector)
import Control.Monad (when)
import System.Exit (exitFailure)

-- L2 norm error
l2Error :: Vector -> Vector -> Double
l2Error xs ys = sqrt $ sum $ zipWith (\a b -> (a - b)^2) xs ys

-- Minimal CVConfig type with explicit Double fields for deltaT
data CVConfig = CVConfig
    { cvLength :: Int
    , deltaT   :: Double
    } deriving (Show, Eq)

main :: IO ()
main = do
    putStrLn "Running Taylor BLUE correction test..."

    -- Synthetic setup
    let dt       = 0.1
        n        = 50
        cvLen    = 12
        times    = [0.0, dt .. dt * fromIntegral (n-1)]
        testTimes = [dt * fromIntegral n, dt * fromIntegral (n+1) .. dt * fromIntegral (n+10)]

        -- Example signals
        polySignal t = 0.5 + 0.3*t - 0.1*t^2 + 0.05*t^3 - 0.005*t^4
        trigSignal t = sin t + 0.5 * cos (2*t)
        piecewiseSignal t = if t < 2 then t else 2 + 0.2*(t-2)^2

        -- Use one of the signals
        buffer = map polySignal times

        -- CV configuration with explicit Double
        config = CVConfig { cvLength = cvLen, deltaT = dt }

    -- Compute correction matrix using separate length and deltaT
    case computeCorrectionMatrix (length buffer) (cvLength config) (deltaT config) of
        Nothing -> putStrLn "Failed to compute correction matrix. Possibly ill-conditioned."
        Just bMatrix -> do
            -- Prepare reduced and full Taylor towers
            let fullTower    = buildTaylorTower buffer
                reducedTower = buildTaylorTower (take (length buffer - cvLen) buffer)

                tFull    = map last fullTower
                tReduced = map last reducedTower

                -- Apply correction
                tCorrected = applyCorrection tReduced tFull bMatrix

                -- Unroll predictions
                totalPadding = cvLen
                predUncorrected = unrollTaylorTowerWithPadding reducedTower totalPadding
                predCorrected   = unrollTaylorTowerWithPadding (map (:[]) tCorrected) totalPadding

                cvActual        = drop (length buffer - cvLen) buffer
                uncorrectedPred = drop (length predUncorrected - cvLen) predUncorrected
                correctedPred   = drop (length predCorrected - cvLen) predCorrected

                errUncorrected = l2Error uncorrectedPred cvActual
                errCorrected   = l2Error correctedPred cvActual

            putStrLn $ "Uncorrected BLUE error: " ++ show errUncorrected
            putStrLn $ "Corrected BLUE error: " ++ show errCorrected

            when (errCorrected > errUncorrected * 1.0001) $ do
                putStrLn "FAIL: Corrected is worse than uncorrected."
                exitFailure

            putStrLn "PASS: Correction is equal or better."
