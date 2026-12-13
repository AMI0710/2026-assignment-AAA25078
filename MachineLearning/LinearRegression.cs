namespace MachineLearning;

///<summary>線形回帰(y = w0 + w^T x) (リッジ回帰)</summary>
public static class LinearRegression
{
    ///<summary>学習</summary>
    ///<param name="X">入力データ．(m,n)行列．各行はデータ点，各列は変数</param>
    ///<param name="y">出力値．m次元ベクトル</param>
    ///<param name="eta">正則化の重み</param>
    ///<returns>バイアス項 (double), n次元の回帰係数ベクトル (double[])</returns>
    public static (double, double[]) Fit(double[,] X, double[] y, double eta)
    {
        int m = X.GetLength(0);
        int n = X.GetLength(1);
        var Xt = new double[m, n + 1];

        for (int i = 0; i < m; i++)
        {
            Xt[i, 0] = 1.0;

            for (int j = 0; j < n; j++)
            {
                Xt[i, j + 1] = X[i, j];
            }
        }
        var XtT = new double[n + 1, m];

        for (int i = 0; i < n + 1; i++)
        {
            for (int j = 0; j < m; j++)
            {
                XtT[i, j] = Xt[j, i];
            }
        }

        var left = LinearAlgebra.Matrix.Multiply(XtT, Xt);

        for (int i = 1; i < n + 1; i++)
        {
            left[i, i] += eta;
        }

        var right = LinearAlgebra.Matrix.Multiply(XtT, y);

        var w = LinearAlgebra.LinearSystem.Solve(left, right);

        double w0 = w[0];
        var result = new double[n];

        for (int i = 0; i < n; i++)
        {
            result[i] = w[i + 1];
        }

        return (w0, result );
    }
}
