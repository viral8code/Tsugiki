namespace Tsugiki.Cores.LongRead
{
    /// <summary>
    /// 別々の分子が端どうしでくっついたリードによって、誤って繋がった所を探して切る
    /// </summary>
    /// <remarks>
    /// 調製のときに断片の端どうしがくっつくと、別々の分節を続けて読んだリードができる。同じ組み合わせが何本も集まれば、延長はそこを越える。
    /// くっついた所では、両側の分節の丸ごとのリードがそこで終わり、越えるリードも相手がばらばらなので、多くがこの配列から離れて別の所へ続く。
    /// 分子の決まった所に切れ目を持つウイルス (T5 など) でも両側のリードはそこで終わるが、越えるリードは同じ相手に続くので、離れるリードの数で見分ける。
    /// 同じ分節どうしがくっついた所は、越えるリードが同じ配列の中に当たって離れないので、両側の配列が互いに並ぶことで見分ける。
    /// </remarks>
    internal static class ChimericJunctionCutter
    {
        #region 定数

        /// <summary>
        /// 通して読んだとみなす、位置の前後の長さ
        /// </summary>
        private const int C_通しの余白 = 100;

        /// <summary>
        /// 当たりの端が、その位置に来ているとみなす幅 (前後)
        /// </summary>
        private const int C_端の幅 = 50;

        /// <summary>
        /// 配列から離れて先へ続くとみなす、当たりの外に残るリードの長さの下限
        /// </summary>
        private const int C_離れる長さの下限 = 300;

        /// <summary>
        /// 継ぎ目とみなすのに要る、両側それぞれの、そこで終わる当たりの数
        /// </summary>
        private const int C_端の数の下限 = 5;

        /// <summary>
        /// 継ぎ目とみなすのに要る、離れるリードの数
        /// </summary>
        private const int C_離れる数の下限 = 3;

        /// <summary>
        /// 継ぎ目とみなす、通して読んだリードの、そこで終わる当たりに対する倍率の上限 (これより少ないとき)
        /// </summary>
        private const double C_端に対する倍率 = 2D;

        /// <summary>
        /// 継ぎ目とみなす、通して読んだリードの、離れるリードに対する倍率の上限 (これより少ないとき)
        /// </summary>
        private const double C_離れる数に対する倍率 = 3D;

        /// <summary>
        /// 1 か所だけでも継ぎ目と言い切れる、通して読んだリードの、そこで終わる当たりに対する倍率の上限
        /// (分子の決まった所に切れ目を持つ T5 では 0.3 以上だった)
        /// </summary>
        private const double C_明らかな倍率 = 0.1D;

        /// <summary>
        /// 同じ分節どうしがくっついた所かを見るときに、位置の左右それぞれで比べる長さの上限
        /// </summary>
        private const int C_比べる長さ = 1000;

        /// <summary>
        /// 両側が互いに並ぶとみなす、短い方のうち当たりが覆う割合の下限
        /// </summary>
        private const double C_並ぶ割合 = 0.5D;

        /// <summary>
        /// 1 つの継ぎ目として扱う幅。端の集まる所もこの範囲で探す (間にバーコードなどが挟まる)
        /// </summary>
        private const int C_継ぎ目の幅 = 150;

        /// <summary>
        /// 継ぎ目の配列として返す、断片の端から外側と内側の長さ
        /// </summary>
        private const int C_継ぎ目の脇 = 40;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 継ぎ目で切った断片
        /// </summary>
        /// <param name="p_集まり">リード</param>
        /// <param name="p_配列">延ばした配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_Is明らかだけ">通して読んだリードがほとんどない継ぎ目だけで切るか</param>
        /// <param name="p_Is同じ分節も">両側が互いに並ぶ所も継ぎ目とみるか (末端の反復が本当に何回も並ぶウイルスもあるので、疑う理由があるときだけ使う)</param>
        /// <returns>線状の断片 (切る所がなければ null) と、切らなかったものも含めた継ぎ目の前後の配列</returns>
        public static (List<byte[]>? A_断片群, List<byte[]> A_継ぎ目群) Get_切った断片群(LongReadSet p_集まり, byte[] p_配列, bool p_Is環, bool p_Is明らかだけ, bool p_Is同じ分節も)
        {
            var l_対象 = LongReadAssembler.Get_当てる対象(p_配列, p_Is環);
            var l_当たり群 = p_集まり.Get_当たり群(l_対象).SelectMany(LongReadAssembler.Get_主な当たり);
            var l_すべての継ぎ目 = Get_継ぎ目群(l_当たり群, l_対象.Length, p_配列, p_Is環, p_Is同じ分節も);
            List<byte[]> l_継ぎ目の配列群 = [.. l_すべての継ぎ目.Select(x => p_配列[Math.Max(0, Math.Min(x.A_終わり, x.A_始まり) - C_継ぎ目の脇)..Math.Min(p_配列.Length, Math.Max(x.A_終わり, x.A_始まり) + C_継ぎ目の脇)])];
            List<(int A_終わり, int A_始まり)> l_継ぎ目群 = [.. l_すべての継ぎ目.Where(x => !p_Is明らかだけ || x.A_比 < C_明らかな倍率).Select(static x => (x.A_終わり, x.A_始まり))];
            if (l_継ぎ目群.Count == 0)
            {
                return (null, l_継ぎ目の配列群);
            }

            List<byte[]> l_結果 = [];
            if (p_Is環)
            {
                // 最初の継ぎ目で開いて、残りの継ぎ目を線の上で切る
                var (l_終わり, l_始まり) = l_継ぎ目群[0];
                byte[] l_二周 = [.. p_配列, .. p_配列];
                var l_から = l_始まり;
                foreach (var (l_次の終わり, l_次の始まり) in l_継ぎ目群.Skip(1))
                {
                    l_結果.Add(l_二周[l_から..Math.Max(l_から, l_次の終わり)]);
                    l_から = l_次の始まり;
                }

                l_結果.Add(l_二周[l_から..Math.Max(l_から, l_終わり + p_配列.Length)]);
                return (l_結果, l_継ぎ目の配列群);
            }

            var l_左 = 0;
            foreach (var (l_終わり, l_始まり) in l_継ぎ目群)
            {
                l_結果.Add(p_配列[l_左..Math.Max(l_左, l_終わり)]);
                l_左 = l_始まり;
            }

            l_結果.Add(p_配列[l_左..]);
            return (l_結果, l_継ぎ目の配列群);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 継ぎ目ごとの、左の断片の終わりと、右の断片の始まりと、通して読んだリードの端の数に対する比
        /// </summary>
        /// <param name="p_当たり群">当たり</param>
        /// <param name="p_対象の長さ">当てた対象の長さ (環なら先頭を足した長さ)</param>
        /// <param name="p_配列">延ばした配列</param>
        /// <param name="p_Is環">環か</param>
        /// <param name="p_Is同じ分節も">両側が互いに並ぶ所も継ぎ目とみるか</param>
        /// <returns>位置の順の継ぎ目</returns>
        private static List<(int A_終わり, int A_始まり, double A_比)> Get_継ぎ目群(IEnumerable<ReadMapping> p_当たり群, int p_対象の長さ, byte[] p_配列, bool p_Is環, bool p_Is同じ分節も)
        {
            var l_長さ = p_配列.Length;
            var l_終わる = new int[l_長さ + 1];
            var l_始まる = new int[l_長さ + 1];
            var l_右へ離れる = new int[l_長さ + 1];
            var l_左へ離れる = new int[l_長さ + 1];
            var l_通す差分 = new int[p_対象の長さ + 1];
            foreach (var l_当たり in p_当たり群)
            {
                // 対象の両端で終わる当たりは、配列がそこまでなだけなので数えない
                if (l_当たり.A_対象開始 > C_端の幅)
                {
                    var l_位置 = l_当たり.A_対象開始 % l_長さ;
                    l_始まる[l_位置]++;
                    l_左へ離れる[l_位置] += l_当たり.A_リード開始 >= C_離れる長さの下限 ? 1 : 0;
                }

                if (l_当たり.A_対象終了 < p_対象の長さ - C_端の幅)
                {
                    var l_位置 = l_当たり.A_対象終了 % l_長さ;
                    l_終わる[l_位置]++;
                    l_右へ離れる[l_位置] += l_当たり.A_リード長 - l_当たり.A_リード終了 >= C_離れる長さの下限 ? 1 : 0;
                }

                if (l_当たり.A_対象終了 - l_当たり.A_対象開始 > 2 * C_通しの余白)
                {
                    l_通す差分[l_当たり.A_対象開始 + C_通しの余白]++;
                    l_通す差分[l_当たり.A_対象終了 - C_通しの余白]--;
                }
            }

            var l_通す = new int[l_長さ];
            for (var (l_位置, l_数) = (0, 0); l_位置 < p_対象の長さ; l_位置++)
            {
                l_数 += l_通す差分[l_位置];
                l_通す[l_位置 % l_長さ] += l_数;
            }

            var (l_終わる窓, l_始まる窓) = (Get_窓の合計(l_終わる, C_端の幅), Get_窓の合計(l_始まる, C_端の幅));
            var (l_右の窓, l_左の窓) = (Get_窓の合計(l_右へ離れる, C_端の幅), Get_窓の合計(l_左へ離れる, C_端の幅));
            List<(int A_終わり, int A_始まり, double A_比)> l_結果 = [];
            var (l_最良, l_最良の比, l_前) = (-1, double.MaxValue, -1);
            var (l_比べた位置, l_Is並ぶ) = (-1, false);
            for (var l_位置 = C_継ぎ目の幅; l_位置 <= l_長さ - C_継ぎ目の幅; l_位置++)
            {
                if (l_最良 >= 0 && l_位置 - l_前 > C_継ぎ目の幅)
                {
                    V_足す(l_最良, l_最良の比);
                    (l_最良, l_最良の比) = (-1, double.MaxValue);
                }

                var l_端の数 = Math.Min(l_終わる窓[l_位置], l_始まる窓[l_位置]);
                var l_離れる数 = Math.Max(l_右の窓[l_位置], l_左の窓[l_位置]);
                if (l_端の数 < C_端の数の下限 || l_離れる数 < C_離れる数の下限
                    || l_通す[l_位置] >= C_端に対する倍率 * l_端の数 || l_通す[l_位置] >= C_離れる数に対する倍率 * l_離れる数)
                {
                    // 決まった末端どうしが繋がった環も、離れるリードがなくて端だけが集まる。両側が並ぶときだけ継ぎ目とみる。
                    // 同じ向きに並ぶと、丸ごとのリードは片方にだけ当たり、端も片側にしか集まらないので、多い方で見る
                    l_端の数 = Math.Max(l_終わる窓[l_位置], l_始まる窓[l_位置]);
                    if (!p_Is同じ分節も || l_端の数 < C_端の数の下限 || l_通す[l_位置] >= C_明らかな倍率 * l_端の数)
                    {
                        continue;
                    }

                    if (l_比べた位置 < 0 || l_位置 - l_比べた位置 > C_端の幅)
                    {
                        (l_比べた位置, l_Is並ぶ) = (l_位置, Is両側が並ぶ(p_配列, l_位置, p_Is環));
                    }

                    if (!l_Is並ぶ)
                    {
                        continue;
                    }
                }

                l_前 = l_位置;
                if ((double)l_通す[l_位置] / l_端の数 is var l_比 && l_比 < l_最良の比)
                {
                    (l_最良, l_最良の比) = (l_位置, l_比);
                }
            }

            if (l_最良 >= 0)
            {
                V_足す(l_最良, l_最良の比);
            }

            return l_結果;

            void V_足す(int p_位置, double p_比)
            {
                // 片側にしか端が集まらなければ、その位置で両側を分ける
                l_結果.Add((Get_集まる位置(l_終わる窓[p_位置] < C_端の数の下限 ? l_始まる : l_終わる, p_位置),
                    Get_集まる位置(l_始まる窓[p_位置] < C_端の数の下限 ? l_終わる : l_始まる, p_位置), p_比));
            }
        }

        /// <summary>
        /// 位置の左右の配列が、どちらかの向きで互いに並ぶか
        /// </summary>
        /// <param name="p_配列">延ばした配列</param>
        /// <param name="p_位置">位置</param>
        /// <param name="p_Is環">環か (端を越えて反対側へ続けて取る)</param>
        /// <returns>短い方の半分以上が並べば true</returns>
        private static bool Is両側が並ぶ(byte[] p_配列, int p_位置, bool p_Is環)
        {
            var l_幅 = p_Is環 ? Math.Min(C_比べる長さ, p_配列.Length / 2) : C_比べる長さ;
            var l_列 = p_Is環 ? [.. p_配列, .. p_配列, .. p_配列] : p_配列;
            var l_中央 = p_Is環 ? p_位置 + p_配列.Length : p_位置;
            var l_左 = l_列[Math.Max(0, l_中央 - l_幅)..l_中央];
            var l_右 = l_列[l_中央..Math.Min(l_列.Length, l_中央 + l_幅)];
            return new MinimizerIndex(l_左).Get_当たり群(0, Minimizer.Get_目印群(l_右), l_右.Length)
                .Any(x => x.A_対象終了 - x.A_対象開始 >= C_並ぶ割合 * Math.Min(l_左.Length, l_右.Length));
        }

        /// <summary>
        /// 継ぎ目の近くで、端がいちばん集まる位置
        /// </summary>
        /// <param name="p_数">位置ごとの端の数</param>
        /// <param name="p_中央">継ぎ目の位置</param>
        /// <returns>位置</returns>
        private static int Get_集まる位置(int[] p_数, int p_中央)
        {
            const int C_まとめる幅 = 5;
            var l_始点 = Math.Max(0, p_中央 - C_継ぎ目の幅);
            var l_窓 = Get_窓の合計(p_数[l_始点..Math.Min(p_数.Length, p_中央 + C_継ぎ目の幅 + 1)], C_まとめる幅);
            return l_始点 + Array.IndexOf(l_窓, l_窓.Max());
        }

        /// <summary>
        /// 位置ごとの、前後の幅の中の合計
        /// </summary>
        /// <param name="p_数">位置ごとの数</param>
        /// <param name="p_幅">幅 (前後)</param>
        /// <returns>合計</returns>
        private static int[] Get_窓の合計(int[] p_数, int p_幅)
        {
            var l_累計 = new int[p_数.Length + 1];
            for (var l_番 = 0; l_番 < p_数.Length; l_番++)
            {
                l_累計[l_番 + 1] = l_累計[l_番] + p_数[l_番];
            }

            return [.. Enumerable.Range(0, p_数.Length).Select(x => l_累計[Math.Min(p_数.Length, x + p_幅 + 1)] - l_累計[Math.Max(0, x - p_幅)])];
        }

        #endregion
    }
}
