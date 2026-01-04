{-# LANGUAGE ScopedTypeVariables #-}

module TestExplicitCorrection where

import Taylor
import ExplicitCorrection
import MatrixInversion (matVec, pinv)

import Control.Monad (when)
import System.Exit (exitFailure)

-- L2 error
l2Error :: [Double] -> [Double] -> Double
l2Error xs ys = sqrt $ sum $ zipWith (\a b -> (a - b)^2) xs ys

main :: IO ()
main = do
    putStrLn "Running explicit vs implicit Taylor BLUE comparison test..."

    -- synthetic setup
    let dt        = 0.1
        times     = [0.0, dt .. 5.0]
        testTimes = [5.1, 5.2 .. 6.0]

        trueCoeffs = [1.0, -0.3, 0.2, -0.05, 0.01]  -- degree 4
        reducedOrder = 2
        fullOrder    = 4

        -- create a simple evaluation function using full Taylor expansion
        eval tCoeffs t = sum $ zipWith (\c i -> c * t^i) tCoeffs [0..]

        signal t = eval trueCoeffs t
        dataVals = map signal times

    -- compute reduced and full Taylor coefficients manually
    let mReduced = take (reducedOrder+1) trueCoeffs
        mFull    = take (fullOrder+1)    trueCoeffs

    -- implicit correction: just zero-pad reduced coefficients
    let implicitCorrected = mReduced ++ replicate (fullOrder - reducedOrder) 0

    -- explicit correction using forward embedding and pseudo-inverse
    let indices = [0 .. length times - 1]
        h       = vandermonde indices dt reducedOrder
        hInv    = pinv h
        explicitCorrected = correctReducedExplicit h hInv mReduced mFull

    -- evaluate on testTimes
    let truthEval    = map signal testTimes
        implicitEval = map (eval implicitCorrected) testTimes
        explicitEval = map (eval explicitCorrected) testTimes

        errImplicit = l2Error truthEval implicitEval
        errExplicit = l2Error truthEval explicitEval

    putStrLn $ "Implicit BLUE error: " ++ show errImplicit
    putStrLn $ "Explicit BLUE error: " ++ show errExplicit

    when (errExplicit > errImplicit * 1.0001) $ do
        putStrLn "FAIL: Explicit correction is worse than implicit."
        exitFailure

    putStrLn "PASS: Explicit correction is equal or better."
