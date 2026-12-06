# 构建与测试

## 编译环境

从源码运行 MolGR 需要 uv、CMake 3.15 或更高版本、C++17 编译器，以及与解释器匹配的 Python 开发头文件。构建过程从当前 Python 环境的 Open Babel 包中读取头文件和库。各平台使用的包见[构建依赖](../../pyproject.toml)。

在仓库根目录运行以下命令。第一步安装开发依赖，第二步用同一环境编译可编辑扩展，最后一行检查扩展是否能加载。

```bash
uv sync --dev --no-install-project
uv pip install -e . --no-build-isolation
uv run --no-sync python -c "import molgr._core"
```

修改 C++ 实现或 pybind11 绑定后，重新执行第二步。绑定签名变化时，运行 `make stubs` 更新类型存根。

## 运行测试

PR 在 Linux、macOS 和 Windows 上分别运行 Python 3.8 至 3.14 的全部 21 个组合。每个组合都检查两种后端。常规套件在 SMILES 双后端回归中选取代表分子，在金属候选回归中覆盖清单里的每一种恢复机制。完整套件会对所有样例执行这些检查，并运行旧版 Python 图等价判定器的回归测试。公开的图等价判定接口和两种重建后端均在常规套件中验证。每个 PR 组合的 GitHub Actions 作业摘要按模块列出用例数、跳过数、失败数和耗时，耗时包含夹具的准备与清理。

日常开发可运行与 GitHub CI 相同的常规检查。去掉 pytest 的筛选条件并运行 `uv run --no-sync python -m pytest`，即可执行含全量样例、压力测试和覆盖率统计的完整套件。

```bash
uv run ruff check src
uv run ruff format --check src
uv run --no-sync python -m pytest --no-cov -m "not exhaustive and not stress"
```

如果改动涉及候选生成、评分或并行执行，请参阅[后端验证](backend-validation.zh-CN.md)。

## 构建与预览文档站

从仓库根目录运行以下命令即可预览中英文页面。uv 会在独立的 Python 3.11 环境中安装锁定的文档依赖，构建时直接读取已有插图。

```bash
uv run --isolated --locked --only-group docs --python 3.11 mkdocs serve
```

打开终端显示的地址。新增页面时，将英文文件加入 [mkdocs.yml](../../mkdocs.yml) 的 `nav`，中文文件放在同一目录，命名为 `原文件名.zh-CN.md`。提交前运行 `uv run --isolated --locked --only-group docs --python 3.11 mkdocs build --strict` 检查导航和链接。

## 发布文档

面向 `main` 或 `develop` 的 PR 会严格构建中英文站点。页首的版本选择器切换文档版本，语言菜单切换同一版本内的中英文页面。

| 入口 | 内容 | 更新时间 |
| --- | --- | --- |
| `baseline/` | 这套双语文档首次合入 `main` 时的快照，也是站点可追溯的最早版本 | 首次归档一次，之后固定 |
| `dev/` | `main` 上的开发文档 | 文档或构建输入合入 `main` 时 |
| `vX.Y.Z/` | 对应正式 Git 标签的中英文快照 | 对应稳定版包成功发布到 PyPI 后归档一次 |
| `latest/` | 已归档的最高稳定版本 | 更高的稳定版本归档后 |

在版本菜单中选择 **Baseline** 可查看最初的双语文档。菜单显示基线的短提交号，站点根目录的 `versions.json` 在 `properties.commit` 中记录完整 Git SHA。即使延后部署或重试，归档也从最初合入的提交构建。

首个正式版快照发布前，首页进入 `dev/`，之后进入 `latest/`。引用基线 API 时可使用 `baseline/zh-CN/docs/reference/api.html`，引用正式版时将 `baseline` 换成完整标签。每个版本的源码链接都指向构建时的提交。基线之前的软件发布记录可查阅[Git 标签](https://github.com/gentle1999/MolGR/tags)。

首次部署需在 **Settings → Pages → Build and deployment → Source** 选择 **GitHub Actions**。如为 `github-pages` 环境设置了部署限制，请允许 `main` 和稳定版标签。要重试，在 **Actions → Documentation → Run workflow** 选择 `main`。留空 `release_tag` 会更新开发文档；填写已发布的稳定标签可恢复该版本的部署。重新运行会复用已归档的快照。[文档工作流](../../.github/workflows/docs.yml)
