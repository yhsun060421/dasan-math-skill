# 手机 Cherry Studio：一个总 Skill + Notion 知识库

> **架构**：GitHub 只放“讲解方法”的**一个总 Skill**；六门课的课程内容全部放在 Notion。
> 手机 Cherry Studio 安装这个总 Skill，并连接 Notion MCP；Notion 一更新，手机端下一次回答就会用最新内容。

## 1. 为什么改成这样

- 课程一直在上、笔记一直在更新，静态 ZIP/知识库每次都要重新导入，很麻烦。
- 现在把“方法”和“内容”分开：
  - **方法**（怎么讲、怎么检索、怎么引用）放在 GitHub 的 `skills/dasan-math-notion/SKILL.md`，很少改。
  - **内容**（定义、定理、例题、考点）放在 Notion 页面「大三上数学课程知识库（全量）」，随时改。
- Notion 修改后 **不需要重装 Skill、不需要重新导入知识库**；下次提问会重新检索。

## 2. 手机端只装一个 Skill

- 安装对象：`https://github.com/yhsun060421/dasan-math-skill/tree/main/skills/dasan-math-notion`
- 该目录下只有一个 `SKILL.md`（总 Skill），约 8 KB。
- **不要再安装** `skills/` 下的分科 Skill，也**不要上传** `packs/` 或 `references/` 静态知识库。
- `skills/`、`packs/`、`references/` 仅作为历史归档保留，手机端不使用。

## 3. Notion 侧

页面：**大三上数学课程知识库（全量）**

页面标题前缀：

| 课程 | 前缀 | 索引页 |
|---|---|---|
| 复分析 | `复分析-` | `复分析-00-索引与考点` |
| 量子计算的数学基础与科学计算 | `量子计算-` | `量子计算-00-索引与考点` |
| 数学在人工智能中的应用 | `AI数学-` | `AI数学-00-索引与考点` |
| 图论及其应用 | `图论-` | `图论-00-索引与考点` |
| 微分方程数值解 | `数值解-` | `数值解-00-索引与考点` |
| 运筹学 | `运筹学-` | `运筹学-00-索引与考点` |

Notion 设置 → 连接 → Notion MCP 中已显示：

```text
已启用的客户端 (1)：Cherry Studio
已连接 1 个
```

## 4. 手机 Cherry Studio 配置

1. 安装总 Skill：在 Cherry Studio 的技能安装入口，使用上面的 `skills/dasan-math-notion/` 目录链接。
2. 打开 Notion MCP：设置 → 插件/MCP → Notion → 连接/授权。
3. 授权工作区「Cabbage的工作空间」，并确保页面「大三上数学课程知识库（全量）」可被访问。
4. 在「数学讲解助手」中启用：
   - 总 Skill `dasan-math-notion`
   - Notion MCP 的搜索/读取工具
5. 不需要再建六个分科知识库，也不需要上传任何静态文件。

## 5. 总 Skill 的检索协议（已写入 SKILL.md）

1. 判断课程；
2. 调用 Notion MCP 搜索：`复分析 柯西积分公式`、`图论 Ore 定理`、`数值解 von Neumann` 等；
3. 选择「大三上数学课程知识库（全量）」下对应前缀的页面，先索引页再章节页；
4. 读取正文；
5. 引用：`依据：Notion / 复分析-05-柯西积分公式与推论（对应第 9、10 次课）`；
6. 查不到时明确说「Notion 知识库未覆盖」或「Notion MCP 未连接」，不编造课程内容。

## 6. 更新流程

- **老师更新课程内容**：直接改 Notion 页面 → 手机端下次提问自动用新内容。
- **讲解方法/检索规则要改**：只改 GitHub 的 `skills/dasan-math-notion/SKILL.md`，手机端重新安装这一个 Skill 即可。
- 不需要再“导出 ZIP → 上传手机 → 重建知识库”。

## 7. 排障

- **回答没有 Notion 引用**：确认助手启用了 Notion MCP 搜索/读取；确认总 Skill 已启用。
- **搜索不到页面**：确认页面标题前缀正确；确认页面已授权给 Cherry Studio；尝试用课程名 + 概念作为 query。
- **MCP 未连接**：在 Notion 设置 → 连接 → Notion MCP 中确认 Cherry Studio 仍为已连接客户端；必要时重新授权。
- **页面内容为空**：Notion 导入时使用了带文件夹的 ZIP 会生成空页；应使用扁平 ZIP。当前「大三上数学课程知识库（全量）」已确认有正文。
