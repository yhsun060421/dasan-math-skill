# 大三上数学课程学习 Skill（Notion 版）

> **GitHub 只放方法，Notion 放内容。**
>
> 手机 Cherry Studio 只安装**一个总 Skill**，通过 **Notion MCP** 检索六门课的课程知识库。
> Notion 更新后，手机端下一次回答自动使用最新内容，无需重装、无需重新导入。

## 六门课

复分析 · 量子计算的数学基础与科学计算 · 数学在人工智能中的应用 ·
图论及其应用 · 微分方程数值解 · 运筹学

## 架构

| 层 | 位置 | 作用 | 更新频率 |
|---|---|---|---|
| 方法 | GitHub `skills/dasan-math-notion/SKILL.md`（总 Skill） | 怎么讲、怎么检索、怎么引用、质量门槛 | 很少改 |
| 内容 | Notion 页面「大三上数学课程知识库（全量）」 | 定义、定理、例题、考点、覆盖范围 | 随课程更新 |

- 手机端只安装 `skills/dasan-math-notion/` 目录下的总 Skill，**不再安装六门课的分科 Skill**。
- 手机端不再上传 `packs/` 或 `references/` 静态知识库。
- `skills/`、`packs/`、`references/` 仅作历史归档保留。

## 手机 Cherry Studio 使用

1. 安装总 Skill：`https://github.com/yhsun060421/dasan-math-skill/tree/main/skills/dasan-math-notion`
2. 连接 Notion MCP：设置 → 插件/MCP → Notion → 授权工作区与页面。
3. 在「数学讲解助手」中启用总 Skill 和 Notion MCP 的搜索/读取工具。
4. 直接提问，例如「复分析：柯西积分公式为什么要求点在闭曲线内部？」。
5. 助手应先检索 Notion，再按 Skill 的方法讲解，并引用类似
   `依据：Notion / 复分析-05-柯西积分公式与推论（第 9、10 次课）`。

详细配置与排障见 [NOTION_MCP.md](NOTION_MCP.md)。

## Notion 页面结构

页面「**大三上数学课程知识库（全量）**」，课程页面前缀：

- `复分析-`
- `量子计算-`
- `AI数学-`
- `图论-`
- `数值解-`
- `运筹学-`

每门课先看 `-00-索引与考点`，再按主题打开章节页。

## 更新流程

- 老师更新课程：直接改 Notion → 手机端下次提问自动生效。
- 讲解方法要改：只改 `skills/dasan-math-notion/SKILL.md`，手机端重装这一个 Skill。
- 不需要再“导出 ZIP → 上传手机 → 重建知识库”。

## 仓库结构

```text
.
├── SKILL.md                         # 与总 Skill 同源（Claude Code 入口）
├── skills/
│   ├── dasan-math-notion/SKILL.md   # 手机端安装的唯一总 Skill
│   └── （其余分科 Skill 为历史归档，手机不用）
├── NOTION_MCP.md                    # 手机 + Notion MCP 配置与排障
├── references/                      # 历史静态知识库（归档，手机不用）
├── packs/                           # 历史单文件知识库（归档，手机不用）
└── README.md
```

## 覆盖边界

以 Notion 页面为准。例如运筹学现有资料缺第 1 次课与第 9 次课以后；复分析覆盖到第 13 次课。
Skill 要求助手在 Notion 未覆盖时明确说明，不虚构。

## 版权与免责声明

- 本项目 fork 自 [tong666-bit/song-hao-math](https://github.com/tong666-bit/song-hao-math)。
- 课程内容版权归原授课教师与学校；本仓库仅作个人学习整理，不用于商业用途。
- 本项目不是学校或授课教师官方出品。
