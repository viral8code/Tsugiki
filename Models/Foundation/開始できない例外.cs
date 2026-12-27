namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// 指定の誤りで実行を始められないことを示す例外 (画面には理由だけを出し、呼び出しの履歴は出さない)
    /// </summary>
    /// <param name="p_理由">始められない理由</param>
    internal sealed class 開始できない例外(string p_理由) : Exception(p_理由);
}
