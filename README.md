# Fly7 双足机器人 · Round 6 零速行走振荡数据

2026 年 12 月 24 日，Fly7 在双脚接触地面、吊架仍提供支撑的条件下，从 LIFT 切入 WALKING。整个 WALKING 阶段的前进、侧移和转向指令均为零，双踝 Roll 仍出现明显振荡。**切换后第 3 到 12 秒，左右踝 Roll 角速度的频谱主峰都在约 33 Hz。**

这是单次实机记录，试次编号为 16643，策略标识为 `round6_gencoord_100hz_omni_identified`。它记录了出现问题时的原始版本，不能用于验证后续平滑切换、降增益或速度滤波的效果。吊架载荷与足底接触力没有独立测量。

[下载完整 ZIP](https://github.com/CZX-041122/fly7-round6-vibration-data/archive/refs/heads/main.zip) · [数据摘要](data/summary.txt) · [文件校验值](SHA256SUMS)

![以切入 Walking 为零点的双踝振荡、右踝目标和反馈及双踝频谱](figures/walking-vibration.png)

## 从哪里开始看

| 文件 | 规模 | 用途 |
| --- | --- | --- |
| [control.csv](data/control.csv) | 5,576 行，122 列，约 99.23 Hz | 状态切换、IMU、速度指令、策略动作、关节目标与反馈、Kp 和 Kd |
| [motors.csv](data/motors.csv) | 47,757 行，164 列，约 849.87 Hz | 电机反馈、力矩与位置指令、解算后的关节状态、EtherCAT 发送和反馈标志 |
| [summary.txt](data/summary.txt) | 采集器原始摘要 | 策略标识、写入行数、队列丢帧数和写盘状态 |
| [踝关节分析图](figures/ankle-audit.png) | PNG | 左右踝频谱、短时间波形及两组离线回放对比 |

两张 CSV 均保留原始字节。采样率根据各表首末时间戳和行数估算。大文件建议下载 ZIP 后在本地读取。解压后在仓库根目录执行 `sha256sum -c SHA256SUMS`，可核对三份原始文件和两张图。

## 定位振荡时间段

总记录约 56.19 秒。下表从控制表首帧计时，图中横轴则从首次进入 WALKING 计时。

| 相对采集开始 | 控制表 seq | 事件 |
| --- | ---: | --- |
| 0.000 s | 0 | PASSIVE |
| 3.623 s | 360 | 第一次 LIFT |
| 22.176 s | 2201 | 返回 PASSIVE |
| 24.514 s | 2432 | 第二次 LIFT |
| 28.163 s | 2793 | 进入 WALKING，图中 0 秒 |
| 50.224 s | 4982 | 最后一帧 WALKING |
| 50.234 s | 4983 | 返回 PASSIVE |

WALKING 共 2,190 帧。两表的 `time_us` 都是主机单调时钟的微秒数。两张表统一减去 **968182072** 再除以 1,000,000，即可得到与图中一致的相对秒数。若要比较切换前后，请保留负时间段。

两张表的记录队列丢帧数和写盘错误均为零。电机表仍出现了 5 条 `PDO feedback unavailable` 记录，其中一条位于 WALKING 末尾的 `seq=42688`。分析反馈时检查 `feedback_ready` 及每个电机的状态和采样时间。仅凭这些事件的先后顺序无法判定振荡根因。

## 字段与对齐方法

- `L`、`R` 表示机器人自身左右侧。髋部有 yaw、roll、pitch 三轴，膝部为 pitch，踝部为 pitch 和 roll。按列名选择关节。角度为 rad，角速度为 rad/s，力矩为 N·m。图中的部分角度已换算为度。
- 控制表中 `mode_before` 和 `mode` 是切换前后状态。`vx_m_s`、`vy_m_s`、`wz_rad_s` 是速度指令。`q_rad_*`、`dq_rad_s_*` 是关节反馈，`target_rad_*` 是处理后的关节目标。`action_*` 是原始策略动作，仅在 `action_valid=1` 时可用。
- IMU 四元数为 xyzw，`imu_acc_m_s2_*` 包含重力，`body_omega_rad_s_*` 是机体角速度，`rpy_rad_x/y/z` 依次对应横滚、俯仰和偏航。
- 电机表的 `L1–L6`、`R1–R6` 是物理电机编号。`tau_est_nm_*` 是电机反馈力矩，不能直接当作关节力矩。分析双踝运动请用 `joint_rad_s_L_ankle_roll` 和 `joint_rad_s_R_ankle_roll` 等解算列。
- `status_*` 的 0、1、2 分别表示不可用、更新、保持。`torque_sent=1` 表示软件发出了对应指令，驱动实际执行情况需结合反馈判断。空白指令不应填成零。
- 追踪一拍控制指令时，按非零 `command_us` 从控制表一对多匹配电机表。追踪策略使用的反馈时，按控制表的 `feedback_us` 匹配电机表的 `time_us`。两表独立采样，不要按行号直接拼接。

## 快速复核双踝频谱

在解压目录中用 Python 3 运行，依赖 NumPy 和 SciPy。示例用实际时间戳把有效反馈插值到等间隔网格，再用 Welch 法估计功率谱。该示例用于复核峰值位置，图中的分窗和数值可能略有差异。

```python
import csv
import numpy as np
from scipy.signal import welch

with open("data/control.csv", newline="") as f:
    t0 = next(int(r["time_us"]) for r in csv.DictReader(f) if r["mode"] == "WALKING")
axes = ["joint_rad_s_L_ankle_roll", "joint_rad_s_R_ankle_roll"]
samples = []
with open("data/motors.csv", newline="") as f:
    for r in csv.DictReader(f):
        t = (int(r["time_us"]) - t0) / 1e6
        if 3 <= t <= 12 and r["feedback_ready"] == "1":
            samples.append([t, float(r[axes[0]]), float(r[axes[1]])])
data = np.array(samples)
grid = np.arange(3, 12, 1 / 850)
for col, axis in enumerate(axes, start=1):
    v = np.interp(grid, data[:, 0], data[:, col])
    freq, power = welch(v, fs=850, nperseg=2048)
    band = (freq >= 5) & (freq <= 80)
    peak = freq[band][np.argmax(power[band])]
    print(axis, round(peak, 2), "Hz")
```

![双踝 Roll 速度频谱、反馈波形和离线对照](figures/ankle-audit.png)

图中下排是对同一段轨迹做的离线对照。左图改变输入信号的频率成分，右图在固定反馈与目标下改变增益。二者都不能代替修改参数后的实机闭环试验。本仓库仅包含测量数据和分析图，不含部署模型或控制程序。
