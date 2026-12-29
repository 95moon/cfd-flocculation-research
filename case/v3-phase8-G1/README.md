# V3 MRF G1

独立的 346,332 单元共形挤出算例。采用 OpenFOAM Foundation 12、60 rpm、标准 k–ε 与 A0 近壁处理。续算起点是由冻结 G0 60 s 流场映射得到的 G1 场。

本地 `full_hybrid.msh` 包含三维实体网格，`planar.msh` 和 `cross_section.geo` 为挤出前的平面划分，`constant/polyMesh` 为 OpenFOAM 网格。已保存的完整时间与分区数据保留在本地。配置、网格生成及映射脚本可用于复现。期间使用的冻结 60 s 场需从本地 V3 基准恢复。

- [网格与运行审核](../../documentation/v3-phase8-G1/README.md)
- [生成、转换与映射步骤](../../documentation/v3-phase8-G1/setup.md)
- [网格文件校验](../../documentation/v3-phase8-G1/mesh-files.csv)
