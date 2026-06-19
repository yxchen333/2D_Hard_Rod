#include"system.h"
#include<chrono>

using namespace std;



int main()
{
	//记录开始时间
	auto start = chrono::steady_clock::now();
	//-----------------------------------------------------------初始化----------------------------------------------------------------------------------------------
	
	double P_end = 0.300;
	//double P_end = 0.0300;
	int annealing_step = 2;//默认值2
	int annealing_step_fe = 2; // 自由能模式的退火步数
	//打开输入输出文件
	ifstream initial("initial.txt");//包含构造函数需要的一切信息，N，r，最后压强和压强退火间隔
	ifstream initial1("initial1.txt");//包含构型文件，目标时间步target_timestep ， k_r_max ， k_theta_max ，P
	ofstream output("snap.dump");
	//构造函数初始化
	System test(initial);
	
	initial >> annealing_step;

	//initial >> P_end >> annealing_step;

	
	//测试直接输出
	test.output(output, 0);
	//-----------------------------------------------------------主程序------------------------------------------------------------------------------------------------
	//压缩蒙卡
	test.mc_npt(P_end, annealing_step);


	//----------------------当pf到达0.75时转NVT计算三个平行组的H_out-------------------------
	
	//----------------------当pf到达0.75时转NVT计算三个平行组的H_out-------------------------
	if (test.get_pf() >= 0.75 - 1e-6)   // 允许微小误差
	{
		test.read_configuration(initial1);
		initial1 >> annealing_step_fe;

		for (int beta_val = 1; beta_val <= 3; ++beta_val)
		{
			// 由于各个beta是彼此独立，每个beta下都进行初始化
			test.init_free_energy();
			test.load_reference_configuration();
			cout << "\n=== Running simulation with test = " << beta_val << " ===" << endl;
			test.mc_nvt_fe(annealing_step, beta_val);   // 运行模拟，传入 beta 用于文件名
		}
	}
	else
	{
		cout << "pf = " << test.get_pf() << " < 0.75, skipping free energy calculation." << endl;
	}

	//记录结束时间
	auto end = chrono::steady_clock::now();
	chrono::duration<double> elapsed = end - start;
	cout << "Total time: " << elapsed.count() << " seconds." << endl;

	//统计用时
	//cout << "It has been running for " << double(clock()) / 60000 << " minites." << endl;
	return 0;
}

