#include"system.h"
#include<chrono>
#include <exception>
#include <stdexcept>

using namespace std;
static bool open_input_file(ifstream& file, const string& name)
{
    const string candidates[] = {
        name,
        string("input/") + name,
        string("../input/") + name,
        string("../../input/") + name
    };

    for (const string& path : candidates)
    {
        file.clear();
        file.open(path);
        if (file.is_open()) return true;
    }
    return false;
}



int main()
{
    try
    {
	//记录开始时间
	auto start = chrono::steady_clock::now();
	//-----------------------------------------------------------初始化----------------------------------------------------------------------------------------------
	
	double P_end = 0.300;
	//double P_end = 0.0300;
	int annealing_step = 2;//默认值2
	int annealing_step_fe = 2; // 自由能模式的退火步数
	//打开输入输出文件
	ifstream initial;
	if (!open_input_file(initial, "initial.txt")) { std::cerr << "Cannot open initial.txt (checked the working directory and input folders)." << std::endl; return 1; }
	ifstream initial1;
	// initial1.txt is only needed if the free-energy stage runs.
	ofstream output("snap.dump");
	//构造函数初始化
	System test(initial);
	
	if (!(initial >> annealing_step) || annealing_step <= 0) { throw std::runtime_error("initial.txt must end with a positive annealing_step."); }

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
		if (!open_input_file(initial1, "initial1.txt")) throw std::runtime_error("Cannot open initial1.txt (checked the working directory and input folders).");
		test.read_configuration(initial1);
		if (!(initial1 >> annealing_step_fe) || annealing_step_fe <= 0) { throw std::runtime_error("initial1.txt must end with a positive free-energy annealing_step."); }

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
    catch (const std::exception& error)
    {
        std::cerr << "Fatal error: " << error.what() << std::endl;
        return 1;
    }
}

