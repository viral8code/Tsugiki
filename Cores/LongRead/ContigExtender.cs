namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 種の配列を、端を越えて続くリードの多数が一致する方へ両端から延ばす
    /// </summary>
    /// <remarks>
    /// 端を越えるリードが 3 本以上あり、端に届いたリードの 2 割以上で、そのうち 7 割以上が同じ続き方をするときだけ延ばす。
    /// 続き方が割れる所 (反復や株の違い) では延ばさずに切る (誤って繋がないことを最も優先する)。
    /// 末尾が先頭に重なったら環として閉じる。末端反復を持つ線状のゲノムもここでは環になりうるので、形は後で分子の端から決める。
    /// </remarks>
    /// <param name="p_リード">組み立てに使うリード</param>
    internal sealed class ContigExtender(LongReadSet p_リード)
    {
        #region 定数

        /// <summary>
        /// 延ばす端として見る長さ
        /// </summary>
        private const int C_末尾の長さ = 3000;

        /// <summary>
        /// 端に届いた、端を越えたとみなす余り
        /// </summary>
        private const int C_端の余裕 = 300;

        /// <summary>
        /// 端を越えて続くとみなす、はみ出しの下限
        /// </summary>
        private const int C_はみ出しの下限 = 50;

        /// <summary>
        /// 続きを比べるとき、接点の位置のずれの許容
        /// </summary>
        private const int C_接点のずれの上限 = 200;

        /// <summary>
        /// 延ばすのに要る、同じ続き方のリードの数
        /// </summary>
        private const int C_支持の下限 = 3;

        /// <summary>
        /// 端に届いたリードのうち、端を越えるリードの割合の下限
        /// </summary>
        private const double C_続く割合の下限 = 0.2D;

        /// <summary>
        /// 端を越えるリードのうち、同じ続き方をするリードの割合の下限
        /// </summary>
        private const double C_一致の割合の下限 = 0.7D;

        /// <summary>
        /// 続きを比べるとき、端の手前から含める長さ
        /// </summary>
        private const int C_手前の長さ = 500;

        /// <summary>
        /// 続きを比べる長さの上限
        /// </summary>
        private const int C_比べる長さ = 6000;

        /// <summary>
        /// 続きを比べるリードの数の上限
        /// </summary>
        private const int C_比べるリードの数 = 200;

        /// <summary>
        /// 続きの案内にするリードの数
        /// </summary>
        private const int C_案内の数 = 5;

        /// <summary>
        /// 1 回に延ばす長さの上限
        /// </summary>
        private const int C_一度に延ばす上限 = 5000;

        /// <summary>
        /// これより短い延びでは打ち切る
        /// </summary>
        private const int C_延びの下限 = 30;

        /// <summary>
        /// 環として閉じるのに要る、末尾と先頭の重なり (短いゲノムでは長さの 1/3)
        /// </summary>
        private const int C_重なりの下限 = 3000;

        /// <summary>
        /// 環の周長を先頭の近くで取り直すときに、末尾の端で決めた周長とのずれを認める幅
        /// </summary>
        private const int C_周長のずれの上限 = 500;

        /// <summary>
        /// 先頭で測った周長を使うのに要る、末尾の端で決めた周長との食い違いの下限 (これ以下の挿入と欠失は磨きで直せる)
        /// </summary>
        private const int C_周長の食い違いの下限 = 30;

        /// <summary>
        /// 重なりを探す先頭の長さ
        /// </summary>
        private const int C_先頭の長さ = 40000;

        /// <summary>
        /// 配列の長さの上限 (ウイルスの大きさを超えて延び続けないように)
        /// </summary>
        private const int C_長さの上限 = 3_000_000;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種を両端から延ばす
        /// </summary>
        /// <param name="p_種">種の配列</param>
        /// <param name="p_Is既出">延ばした分が、既に作った配列の中かを返す</param>
        /// <returns>延ばした配列と、環に閉じたか (閉じたら重なりを除いた 1 周)</returns>
        public (byte[] A_配列, bool A_Is環) Get_延ばした配列(byte[] p_種, Func<byte[], bool> p_Is既出)
        {
            var l_配列 = p_種;
            for (var l_端 = 0; l_端 < 2; l_端++)
            {
                while (l_配列.Length < C_長さの上限 && this.Get_右へ延ばした配列(l_配列) is { } l_次)
                {
                    // 既に組んだ配列へ入ったら、そこから先は延ばさない
                    var l_足した分 = l_次.Length - l_配列.Length;
                    if (l_足した分 >= C_末尾の長さ / 3 && p_Is既出(l_次[^l_足した分..]))
                    {
                        break;
                    }

                    l_配列 = l_次;
                    if (Get_閉じた環(l_配列) is { } l_環)
                    {
                        return (l_端 == 0 ? l_環 : LongSequence.Get_逆相補(l_環), true);
                    }
                }

                l_配列 = LongSequence.Get_逆相補(l_配列);
            }

            return (l_配列, false);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 右の端を 1 段延ばす
        /// </summary>
        /// <param name="p_配列">今の配列</param>
        /// <returns>延ばした配列、延ばせなければ null</returns>
        private byte[]? Get_右へ延ばした配列(byte[] p_配列)
        {
            var l_ずれ = Math.Max(0, p_配列.Length - C_末尾の長さ);
            var l_末尾 = p_配列.AsSpan(l_ずれ);
            var l_長さ = l_末尾.Length;
            var l_当たり群 = p_リード.Get_当たり群(l_末尾);

            var l_終わる数 = 0;
            List<(ReadMapping A_当たり, int A_はみ出し, byte[] A_続き, int A_接点)> l_続く = [];
            foreach (var l_一覧 in l_当たり群)
            {
                if (l_一覧.Count == 0)
                {
                    continue;
                }

                var l_当たり = l_一覧[0];
                var l_Is左が正しい = l_当たり.A_対象開始 <= C_端の余裕 || l_当たり.A_リード開始 <= C_端の余裕;
                var l_Is端に届く = l_当たり.A_対象終了 >= l_長さ - C_端の余裕;
                if (!l_Is左が正しい || l_当たり.A_対象終了 - l_当たり.A_対象開始 < Math.Min(C_手前の長さ, l_長さ / 2))
                {
                    continue;
                }

                if (!l_Is端に届く)
                {
                    // 端より手前で配列と分かれて先へ続くリードは、延ばせない側に数える
                    if (l_当たり.A_リード長 - l_当たり.A_リード終了 >= C_手前の長さ)
                    {
                        l_終わる数++;
                    }

                    continue;
                }

                var l_端のリード位置 = l_当たり.A_リード終了 + (l_長さ - l_当たり.A_対象終了);
                var l_はみ出し = l_当たり.A_リード長 - l_端のリード位置;
                if (l_はみ出し < C_はみ出しの下限)
                {
                    l_終わる数++;
                    continue;
                }

                var l_リード = p_リード.Get_向きを揃えたリード(l_当たり);
                var l_始まり = Math.Max(0, l_端のリード位置 - C_手前の長さ);
                var l_続き = l_リード.AsSpan(l_始まり, Math.Min(C_比べる長さ, l_リード.Length - l_始まり)).ToArray();
                l_続く.Add((l_当たり, l_はみ出し, l_続き, l_端のリード位置 - l_始まり));
            }

            if (l_続く.Count < C_支持の下限 || l_続く.Count < C_続く割合の下限 * (l_続く.Count + l_終わる数))
            {
                return null;
            }

            if (l_続く.Count > C_比べるリードの数)
            {
                // 深いデータでは等間隔に間引いて比べる
                var l_全部 = l_続く;
                l_続く = [.. Enumerable.Range(0, C_比べるリードの数).Select(x => l_全部[(int)((long)x * l_全部.Count / C_比べるリードの数)])];
            }

            var l_目印群 = l_続く.Select(static x => Minimizer.Get_目印群(x.A_続き)).ToList();
            var l_案内群 = Enumerable.Range(0, l_続く.Count).OrderByDescending(x => Math.Min(l_続く[x].A_はみ出し, C_比べる長さ)).ThenBy(static x => x).Take(C_案内の数);
            var l_最良の案内 = -1;
            List<int> l_最良の仲間 = [];
            foreach (var l_案内 in l_案内群)
            {
                var (_, _, l_案内の列, l_案内の接点) = l_続く[l_案内];
                var l_索引 = new MinimizerIndex(l_案内の列);
                List<int> l_仲間 = [l_案内];
                for (var l_番 = 0; l_番 < l_続く.Count; l_番++)
                {
                    if (l_番 == l_案内)
                    {
                        continue;
                    }

                    var (_, _, l_列, l_接点) = l_続く[l_番];
                    var l_当たり = l_索引.Get_当たり群(l_番, l_目印群[l_番], l_列.Length).FirstOrDefault(static x => !x.A_Is逆);
                    if (l_当たり is not null
                        && Math.Abs(l_当たり.A_対象開始 - l_案内の接点 - (l_当たり.A_リード開始 - l_接点)) <= C_接点のずれの上限
                        && Math.Min(l_当たり.A_対象開始, l_当たり.A_リード開始) <= C_端の余裕
                        && (l_当たり.A_対象終了 >= l_案内の列.Length - C_端の余裕 || l_当たり.A_リード終了 >= l_列.Length - C_端の余裕))
                    {
                        l_仲間.Add(l_番);
                    }
                }

                if (l_仲間.Count > l_最良の仲間.Count)
                {
                    l_最良の案内 = l_案内;
                    l_最良の仲間 = l_仲間;
                }
            }

            if (l_最良の仲間.Count < C_支持の下限 || l_最良の仲間.Count < C_一致の割合の下限 * l_続く.Count)
            {
                return null;
            }

            var l_選んだ = l_続く[l_最良の案内];
            var l_支持される長さ = l_最良の仲間.Select(x => l_続く[x].A_はみ出し).OrderByDescending(static x => x).ElementAt(C_支持の下限 - 1);
            var l_延ばす長さ = Math.Min(Math.Min(l_支持される長さ, l_選んだ.A_はみ出し), C_一度に延ばす上限);
            var l_案内のリード = p_リード.Get_向きを揃えたリード(l_選んだ.A_当たり);
            var l_から = l_選んだ.A_当たり.A_リード終了;
            var l_まで = Math.Min(l_案内のリード.Length, l_から + (l_長さ - l_選んだ.A_当たり.A_対象終了) + l_延ばす長さ);
            var l_残す長さ = l_ずれ + l_選んだ.A_当たり.A_対象終了;
            if (l_残す長さ + (l_まで - l_から) - p_配列.Length < C_延びの下限)
            {
                return null;
            }

            var l_結果 = new byte[l_残す長さ + (l_まで - l_から)];
            p_配列.AsSpan(0, l_残す長さ).CopyTo(l_結果);
            l_案内のリード.AsSpan(l_から, l_まで - l_から).CopyTo(l_結果.AsSpan(l_残す長さ));
            return l_結果;
        }

        /// <summary>
        /// 末尾が先頭に重なっていれば、重なりを除いた 1 周を返す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>1 周、閉じていなければ null</returns>
        internal static byte[]? Get_閉じた環(byte[] p_配列)
        {
            var l_長さ = p_配列.Length;
            var l_下限 = Math.Max(1000, Math.Min(C_重なりの下限, l_長さ / 3));
            if (l_長さ < 2 * l_下限)
            {
                return null;
            }

            var l_末尾の長さ = Math.Min(C_末尾の長さ, l_下限);
            var l_末尾 = p_配列.AsSpan(l_長さ - l_末尾の長さ);
            var l_索引 = new MinimizerIndex(p_配列.AsSpan(0, Math.Min(l_長さ - l_末尾の長さ, C_先頭の長さ)));
            var l_当たり = l_索引.Get_当たり群(0, Minimizer.Get_目印群(l_末尾), l_末尾の長さ)
                .FirstOrDefault(x => !x.A_Is逆 && x.A_リード終了 >= l_末尾の長さ - C_端の余裕 && x.A_リード開始 <= C_端の余裕);
            if (l_当たり is null)
            {
                return null;
            }

            // 末尾の列の位置がリードの側、先頭が対象の側
            var l_周長 = l_長さ - l_末尾の長さ + l_当たり.A_リード位置群[^1] - l_当たり.A_対象位置群[^1];
            if (l_周長 < l_下限 || l_長さ - l_周長 < l_下限)
            {
                return null;
            }

            // 重なり全体が先頭と揃うことを確かめる
            var l_重なり = p_配列.AsSpan(l_周長);
            var l_確かめ = new MinimizerIndex(p_配列.AsSpan(0, Math.Min(l_周長, l_重なり.Length + C_端の余裕)));
            var l_揃う長さ = l_確かめ.Get_当たり群(0, Minimizer.Get_目印群(l_重なり), l_重なり.Length)
                .Where(static x => !x.A_Is逆).Sum(static x => x.A_リード終了 - x.A_リード開始);
            return l_揃う長さ >= 0.8D * l_重なり.Length ? p_配列[..Get_先頭で測った周長(p_配列, l_周長)] : null;
        }

        /// <summary>
        /// 重なりを先頭に当て直して、先頭の 1 塩基目が次に現れる位置 (周長) を測る
        /// </summary>
        /// <remarks>
        /// 延ばした配列はリードの読みのままなので、先頭の側と末尾の側で挿入と欠失の偏りが違う。
        /// 末尾の端の目印で測った周長で先頭から切ると、その間の偏りの差だけ閉じ目が二重になったり欠けたりする
        /// (磨きでは直せない長さになる)。切る位置は先頭なので、先頭の目印から 1 塩基目まで並べて遡った位置を周長にする。
        /// 食い違いが小さければ磨きで直るので、元の周長のままにする (切る位置が数塩基動くだけで、磨きの区切りが変わって結果が揺れる)。
        /// </remarks>
        /// <param name="p_配列">末尾が先頭に重なる配列</param>
        /// <param name="p_周長">末尾の端の目印で測った周長</param>
        /// <returns>先頭の 1 塩基目が次に現れる位置、当たりがないか元の周長との食い違いが小さければ元の周長</returns>
        private static int Get_先頭で測った周長(byte[] p_配列, int p_周長)
        {
            var l_始点 = Math.Max(1, p_周長 - C_周長のずれの上限);
            var l_重なり = p_配列.AsSpan(l_始点);
            var l_索引 = new MinimizerIndex(p_配列.AsSpan(0, Math.Min(p_周長, l_重なり.Length)));
            var l_当たり = l_索引.Get_当たり群(0, Minimizer.Get_目印群(l_重なり), l_重なり.Length)
                .Where(x => !x.A_Is逆 && Math.Abs(l_始点 + x.A_リード開始 - x.A_対象開始 - p_周長) <= C_周長のずれの上限)
                .MinBy(static x => x.A_対象開始);
            if (l_当たり is null || l_当たり.A_対象開始 > C_端の余裕)
            {
                return p_周長;
            }

            // 目印 1 つの偶然の一致に引かれないよう、並びの 3 つ目の目印から遡る
            var l_番 = Math.Min(2, l_当たり.A_対象位置群.Length - 1);
            var l_先頭の位置 = l_当たり.A_対象位置群[l_番];
            var l_後の位置 = l_始点 + l_当たり.A_リード位置群[l_番];
            var l_測った周長 = l_後の位置 - Get_遡る長さ(p_配列.AsSpan(0, l_先頭の位置), p_配列.AsSpan(0, l_後の位置));
            return Math.Abs(l_測った周長 - p_周長) <= C_周長の食い違いの下限 ? p_周長 : l_測った周長;
        }

        /// <summary>
        /// 先頭の列が、後ろの列の末尾のどれだけの長さに当たるか (得点が最大の長さ、同じなら先頭の列の長さに近い方)
        /// </summary>
        /// <remarks>
        /// 一致を 1、置換・挿入・欠失を -1 とする。編集距離だけでは、先頭の数塩基を置換に数える並びが挿入の並びと同点になり、
        /// 一致の少ない方を取ることがあるため。
        /// </remarks>
        /// <param name="p_先頭">全体を当てる列</param>
        /// <param name="p_後">末尾を当てる列</param>
        /// <returns>当たる末尾の長さ</returns>
        private static int Get_遡る長さ(ReadOnlySpan<byte> p_先頭, ReadOnlySpan<byte> p_後)
        {
            var l_n = p_先頭.Length;
            var l_m = Math.Min(p_後.Length, l_n + (l_n / 2) + 20);

            // 両方とも末尾から並べる (行が後ろの列の末尾の長さ)
            var l_行 = new int[l_n + 1];
            for (var l_i = 0; l_i <= l_n; l_i++)
            {
                l_行[l_i] = -l_i;
            }

            var l_最良 = l_行[l_n];
            var l_最良の長さ = 0;
            for (var l_j = 1; l_j <= l_m; l_j++)
            {
                var l_斜め = l_行[0];
                l_行[0] = -l_j;
                for (var l_i = 1; l_i <= l_n; l_i++)
                {
                    var l_値 = Math.Max(l_斜め + (p_先頭[l_n - l_i] == p_後[p_後.Length - l_j] ? 1 : -1), Math.Max(l_行[l_i], l_行[l_i - 1]) - 1);
                    l_斜め = l_行[l_i];
                    l_行[l_i] = l_値;
                }

                if (l_行[l_n] > l_最良 || (l_行[l_n] == l_最良 && Math.Abs(l_j - l_n) < Math.Abs(l_最良の長さ - l_n)))
                {
                    l_最良 = l_行[l_n];
                    l_最良の長さ = l_j;
                }
            }

            return l_最良の長さ;
        }

        #endregion
    }
}
