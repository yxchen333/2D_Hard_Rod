
#include"particles.h"
#include <stdexcept>

class System
{
public:
	~System(); // 析构函数
	// 禁用拷贝构造和拷贝赋值
	System(const System&) = delete;
	System& operator=(const System&) = delete;
	System();
	System(ifstream& initial);
	void mc_npt(double P_end, int annealing_step);
	void output(ofstream& structure, int timestep);

	void read_configuration(ifstream& config) {
		//读取配置参数
		if (!(config >> dump_filename >> target_timestep >> k_x_max >> k_theta_max >> P))
		{
		    throw std::runtime_error("initial1.txt must contain dump filename, timestep, two spring constants, and pressure.");
		}

		cout << "FreeEnergyMode configuration:" << endl;
		cout << "Dump file：" << dump_filename << endl;
		cout << "Target timestep：" << target_timestep << endl;
		cout << "Position spring constant k_x_max: " << k_x_max << endl;
		cout << "Angular spring constant k_theta_max: " << k_theta_max << endl;
		cout << "npt pressure P: " << P << endl;
		//init_free_energy();
		//load_reference_configuration();

	};
	void init_free_energy();
	void load_reference_configuration();
	void mc_nvt_fe(int annealing_step, int beta1);

	double get_pf() const { return packing_fraction; }   // 假设成员变量名为 pf_
	
	

private:
	RigidRod* particles = nullptr;
	int N = 0;
	double R_in;//系统的半径
	double R_out;
	double P = 0.3;//体系压强,npt相关

	//模拟相关
	double packing_fraction;
	double delta_x, delta_theta;//mc移动范围
	double beta = 1;

	bool CheckBoundary(const RigidRod& rod);//边界重叠判定
	bool if_overlap_unit(int pointer);
	int if_overlap_unit_answer(int pointer);
	bool if_overlap_sys();
	bool attempt_move_x(int pointer, double delta_x);//尝试平移方块
	bool attempt_move_theta(int pointer, double delta_theta);//尝试旋转方块

	//计算自由能相关
	double k_x_max; // 位置弹簧劲度系数 (对应 λ1)
	double k_theta_max; // 角度弹簧劲度系数 (对应 λ2)
	string dump_filename;//输入文件名
	int target_timestep;//需要的帧数
	double target_packing_fraction;//初始构型算出来的

	Vec2* reference_positions = nullptr;
	double* reference_thetas = nullptr;
	bool reference_loaded = false; // 是否加载了参考构型
	// 添加用于记录均方位移的变量
	double calculate_position_energy_for_particle(int index, double k_x); // 计算单个粒子的位置弹簧势能
	double calculate_angular_energy_for_particle(int index, double k_theta); // 计算单个粒子的角度弹簧势能
	double calculate_particle_spring_energy(int index, double k_x, double k_theta); // 计算单个粒子的弹簧势能
	double calculate_spring_energy(double k_x, double k_theta); // 计算弹簧势能

	bool attempt_move_x_fe(int pointer, double delta_x, double k_x);//计算自由能,平移硬棒
	bool attempt_move_theta_fe(int pointer, double delta_theta, double k_theta);//计算自由能,旋转硬棒

	double compute_theta_msd();
	double compute_position_msd();
	bool mc_nvt_fe_pure(double k_x, double k_theta, int annealing_step);

};



