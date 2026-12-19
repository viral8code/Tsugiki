using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using Tsugiki.Commons;
using Tsugiki.Models.Foundation;
using Xunit;

namespace Tsugiki.Tests.Common
{
    /// <summary>
    /// 標準の画面に出す文言の検査
    /// </summary>
    public class ScreenMessageCatalogTests
    {
        #region 定数

        /// <summary>
        /// 内訳の行の目印
        /// </summary>
        private const string C_内訳の目印 = "\n    ";

        /// <summary>
        /// 内訳として残る行
        /// </summary>
        private const string C_内訳の行 = "[Debug] 内訳";

        /// <summary>
        /// 画面にだけ出す行
        /// </summary>
        private const string C_画面だけの行 = "画面だけの要約";

        /// <summary>
        /// カタログを通さない行
        /// </summary>
        private const string C_そのままの行 = "そのままの内訳";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// どの文言も全量の文言の引数の数で絞れて、行数が言語で変わらない
        /// </summary>
        [Fact]
        public void V_全てのIDを絞っても引数の番号が合い行数が言語で揃う()
        {
            foreach (var l_ID in Enum.GetValues<メッセージID>())
            {
                var l_引数の数 = Regex.Matches(MessageCatalog.Get_書式(言語.英語, l_ID), @"(?<!\{)\{(\d+)").Select(x => int.Parse(x.Groups[1].Value) + 1).DefaultIfEmpty(0).Max();
                var l_引数 = Enumerable.Range(1, l_引数の数).Cast<object?>().ToArray();
                var l_行数 = Enum.GetValues<言語>().Select(x => ScreenMessageCatalog.Get_画面の文(x, l_ID, l_引数, C_画面だけの行)?.Split('\n').Length ?? 0).Distinct();
                _ = Assert.Single(l_行数);
            }
        }

        #endregion
    }
}
