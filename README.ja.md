# 一般魔法理論

*General Magic Theory*

[English](README.md) | 日本語

よくあるファンタジーの魔法が、もし物理法則だったら。その世界には、どんな文明ができるのか。
それを必要以上に真面目に考えてみた、趣味の思考実験です。

| | 日本語 | 英語 |
|---|---|---|
| **第2版**（2026年12月26日） | [PDF](paper/general-magic-theory-v2-ja.pdf) | [PDF](paper/general-magic-theory-v2-en.pdf) |
| 第1版（2026年12月24日） | [PDF](paper/general-magic-theory-ja.pdf) | [PDF](paper/general-magic-theory-en.pdf) |

公開から2日後、第1版は鍋の水で破綻していることがわかりました。水が、沸く前に自壊します。
第2版は、第1版の自己批判から始めて理論を改訂したものです。第1版は、間違いも含めてそのまま残してあります。

## 読む前に

これは論文の形をした冗談です。考えていて楽しかったので形にした、というだけのものです。

- 架空の世界の話であり、現実の物理について何かを主張するものではありません。残念ながら、魔力は見つかっていません。
- 査読は受けておらず、投稿の予定もありません。
- 問いと基本の発想（魔力をテンソル場とみなすことや、魔法陣の計算機など）、仮説の取捨選択は作者によるものです。そこからの理論の具体化は生成AI（ChatGPT と Claude）との対話で進め、数値計算、図、文章には生成AIを全面的に使っています。
- 計算と参考文献は、独立した検証を受けていません。第1版には実際に間違いがあり、第2版にもあると思うので、気楽に読んでください。

## 中身

| 場所 | 内容 |
|---|---|
| [`paper/`](paper) | 論文のPDF（第2版のファイルは名前に `v2` が付く） |
| [`tex/`](tex) | LaTeXソース（日本語版は XeLaTeX と Noto CJK フォント、英語版は pdfLaTeX か XeLaTeX） |
| [`simulations/`](simulations) | 概算と数値計算のコード |
| [`data/`](data) | 計算結果 |
| [`figures/`](figures) | 論文の図 |

## ライセンス

論文、文章、図、データは [CC BY 4.0](LICENSE)、`simulations/` のコードは [MIT License](simulations/LICENSE) です。

Stefanus Benedictus Catarractes, 2026
