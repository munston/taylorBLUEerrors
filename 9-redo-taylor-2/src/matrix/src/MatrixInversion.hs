{-# LANGUAGE ScopedTypeVariables #-}

module MatrixInversion 
    ( Matrix
    , Vector
    , l2Error 
    , invertMatrix
    , pinv 
    , matMul
    , matVec
    , matTranspose
    , cleanZeros
    , printMatrix
    ) where

l2Error :: [Double] -> [Double] -> Double
l2Error xs ys = sqrt $ sum $ zipWith (\a b -> (a - b) ^ 2) xs ys

type Matrix = [[Double]]
type Vector = [Double]

cleanZeros :: Matrix -> Matrix
cleanZeros = map (map clean)
  where clean x = if abs x < 1e-10 then 0 else x

printMatrix :: Matrix -> IO ()
printMatrix m = mapM_ printRow m
  where
    printRow row = putStrLn $ unwords $ map formatNum row
    formatNum x = let s = show x in take 10 $ s ++ replicate 10 ' '

-- Gauss-Jordan inversion
invertMatrix :: Matrix -> Maybe Matrix
invertMatrix m
    | rows /= cols = Nothing
    | otherwise = gaussJordan augmented
  where
    rows = length m
    cols = length (head m)
    identity = [[ if i == j then 1 else 0 | j <- [0..cols-1]] | i <- [0..rows-1]]
    augmented = zipWith (++) m identity

gaussJordan :: Matrix -> Maybe Matrix
gaussJordan m = do
    reduced <- forwardElimination m 0
    result <- backSubstitution reduced (length reduced - 1)
    return $ map (drop (length result)) result

forwardElimination :: Matrix -> Int -> Maybe Matrix
forwardElimination m row
    | row >= length m = Just m
    | otherwise = do
        m' <- pivotRow m row
        let m'' = eliminateColumn m' row
        forwardElimination m'' (row + 1)

pivotRow :: Matrix -> Int -> Maybe Matrix
pivotRow m row =
    case findPivot m row row of
        Nothing -> Nothing
        Just pivotIdx -> Just $ swapRows m row pivotIdx

findPivot :: Matrix -> Int -> Int -> Maybe Int
findPivot m col row
    | row >= length m = Nothing
    | abs (m !! row !! col) > 1e-10 = Just row
    | otherwise = findPivot m col (row + 1)

swapRows :: Matrix -> Int -> Int -> Matrix
swapRows m i j =
    [ if k == i then m !! j
      else if k == j then m !! i
      else m !! k
    | k <- [0..length m - 1]]

eliminateColumn :: Matrix -> Int -> Matrix
eliminateColumn m row =
    [ if i <= row then m !! i
      else let pivot = m !! row !! row
               factor = (m !! i !! row) / pivot
           in zipWith (\a b -> a - factor * b) (m !! i) (m !! row)
    | i <- [0..length m - 1]]

backSubstitution :: Matrix -> Int -> Maybe Matrix
backSubstitution m row
    | row < 0 = Just m
    | abs (m !! row !! row) < 1e-10 = Nothing
    | otherwise = do
        let m' = scaleRow m row
            m'' = eliminateAbove m' row
        backSubstitution m'' (row - 1)

scaleRow :: Matrix -> Int -> Matrix
scaleRow m row =
    [ if i /= row then m !! i
      else let pivot = m !! row !! row
           in map (/ pivot) (m !! i)
    | i <- [0..length m - 1]]

eliminateAbove :: Matrix -> Int -> Matrix
eliminateAbove m row =
    [ if i >= row then m !! i
      else let factor = m !! i !! row
           in zipWith (\a b -> a - factor * b) (m !! i) (m !! row)
    | i <- [0..length m - 1]]

matMul :: Matrix -> Matrix -> Matrix
matMul a b =
    [[sum $ zipWith (*) row col | col <- matTranspose b] | row <- a]

matVec :: Matrix -> Vector -> Vector
matVec m v = [sum $ zipWith (*) row v | row <- m]

matTranspose :: Matrix -> Matrix
matTranspose = foldr (zipWith (:)) (repeat [])

-- Pseudo-inverse using (Hᵀ H)^(-1) Hᵀ
pinv :: Matrix -> Matrix
pinv h =
  case invertMatrix (matMul (matTranspose h) h) of
    Just inv -> matMul inv (matTranspose h)
    Nothing  -> error "Cannot compute pseudo-inverse: singular matrix"
