//! 零依赖的 2D 旋转天钩核心库。
//!
//! - [`physics`]：11 质点 / 10 段单边弹簧-阻尼系绳，浮动原点 + Velocity Verlet，平衡态初始化、捕获与抛载
//! - [`control`]：脊髓（无源泄压阀）、小脑（静默门控 re-trim）、大脑（a + e 耦合切向推力）、相位控制器
//! - [`rendezvous`]：交会预扫描、亚轨道载荷、在线射击求解

pub mod control;
pub mod physics;
#[cfg(feature = "campaign")]
pub mod rendezvous;
