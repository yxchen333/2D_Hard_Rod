#include"system.h"
#include <cmath>
#include <limits>
#include <stdexcept>

// 在 system.cpp 中实现析构函数
System::~System() {
	delete[] particles;
	delete[] reference_positions;
	delete[] reference_thetas;
}

System::System()
{
	;
}

System::System(ifstream& initial)
{
    double pp1 = 0.0;
    double rl = 0.0;
    double rr = 0.5;
    double Routl = 0.0;

    if (!(initial >> Routl >> pp1 >> rl))
    {
        throw std::runtime_error("initial.txt must begin with outer-radius scale, inner/outer radius ratio, and rod length.");
    }
    if (!std::isfinite(Routl) || !std::isfinite(pp1) || !std::isfinite(rl) ||
        Routl <= 0.0 || pp1 < 0.0 || pp1 >= 1.0 || rl <= 0.0)
    {
        throw std::runtime_error("initial.txt contains invalid geometry values.");
    }

    const double requested_particles =
        0.75 * Routl * Routl * rl * rl * constants::pi / (constants::pi / 4.0 + rl);
    if (!std::isfinite(requested_particles) || requested_particles < 1.0 ||
        requested_particles > static_cast<double>(std::numeric_limits<int>::max()))
    {
        throw std::runtime_error("initial.txt produces an invalid particle count.");
    }
    N = static_cast<int>(requested_particles);
	double pf_init = 0.02;
	R_out = sqrt(N * (rl * 1 + constants::pi * 0.5 * 0.5) / (pf_init) / (constants::pi * (1 - pp1 * pp1)));
	R_in = R_out * pp1;
	particles = new RigidRod[N];
	for (int i = 0; i < N; i++)
	{
		double c_t = constants::pi * 2 * dis(gen);
		double c_r = R_in + dis(gen) * (R_out - R_in);
		double theta_ = dis(gen) * constants::pi;
		particles[i] = RigidRod(c_r * cos(c_t), c_r * sin(c_t), theta_, rl, rr);//center.x = x_;center.y = y_;	theta = theta_;length = l_;radius = r_;

	}
	if (rl > 6)P = 0.003;
	else if(rl>3)P = 0.005;
	else P=0.008;
	//输出本次运行参数信息
	cout << "粒子数：" << N << endl;
	std::cout << "圆环内外径比: " << pp1 << endl;
	cout << "棒长：" << rl << endl;

	double packing_fraction_now = N * (rl * rr * 2 + rr * rr * constants::pi) / (R_out * R_out - R_in * R_in) / constants::pi;
	//cout << "初始化密度为：" << packing_fraction_now<<endl;

}
//System::System(ifstream& initial_test)
//{
//	double r = 0;
//	N = 1015;
//	double pp1=0;
//	R_out = 68;
//	
//	double b = 15;
//	double radius =0.4;
//	double length = b*radius*2;//15*0.4*2=12;
//	std::cout << "长径比：L/D:" << b << endl;
//
//	
//	R_in = R_out * pp1;
//	particles = new RigidRod[N];
//	for (int i = 0; i < N; i++)
//	{
//		initial_test >> particles[i].center.x >> particles[i].center.y >> particles[i].theta;
//		
//		particles[i] = RigidRod(particles[i].center.x, particles[i].center.y, particles[i].theta, length, radius);//center.x = x_;center.y = y_;	theta = theta_;length = l_;radius = r_;
//
//	}
//}
void System::output(ofstream& outfile_snap, int timestep)
{
	//时间步
	outfile_snap << "ITEM: TIMESTEP\n" << timestep << "\nITEM: NUMBER OF ATOMS\n" << N  << "\nITEM: BOX BOUNDS pp pp pp\n";
	//box尺寸
	outfile_snap << -R_out << " " << R_out << endl << -R_out << " " << R_out << endl << -1 << " " << 1 << endl;
	//parameter
	outfile_snap << "ITEM: ATOMS id type x y z theta c_shape[1] c_shape[2] c_shape[3] c_orient[1] c_orient[2] c_orient[3] c_orient[4] lap\n";
	for (int i = 0; i < N; i++)
	{
		//double phi_snap = 1.5 * constants::pi - particles[i].theta;

		//粒子id
		outfile_snap << i + 1 << ' ';

		//粒子种类
		if (if_overlap_unit(i)) outfile_snap << 2;
		else outfile_snap << 1;

		//坐标
		outfile_snap << ' ' << particles[i].center.x << " " << particles[i].center.y << " " << 0 << " " << particles[i].theta << " ";

		//形状
		outfile_snap << particles[i].radius << ' ' << particles[i].length << ' ' << particles[i].length << ' ';

		//四元数
		double q[4];
		particles[i].compute_quat(q);
		outfile_snap << q[1] << ' ' << q[2] << ' ' << q[3] << " " << q[0] << " ";
		//outfile_snap<< 0 << ' ' << sin(0.5 * phi_snap) << ' ' << 0 << ' ' << cos(0.5 * phi_snap) << endl;

		//测试信息
		outfile_snap << if_overlap_unit_answer(i) << endl;
	}
	//输出中心小圆
	//outfile_snap << N + 1 << " " << 3 << " " << 0 << ' ' << 0 << " " << 0 << " " << 0 << " " << R_in << " " << R_in << " " << R_in << " " << 0 << " " << 0 << ' ' << 0 << " " << 0 << " " << 0 << endl;
	//这段代码的功能是向文件outfile_snap中写入一个中心位于原点、半径为R_in的圆形或球体的参数

}

void System::mc_npt(double P_end, int annealing_step)
{
	//初始化
	// 
	//npt相关参数
	//P = 0.009;//设置初始压强为0.01，大致对应于不到0.1的pkf
	double annealing_interval = 0.001;
	double V = (R_out * R_out - R_in * R_in) * constants::pi;//初始面积
	double beta = 1;//KT^-1,暂定为1
	int step_v = 0;//体积变化的次数
	int accept_v = 0;//体积变化接受数
	double delta_v = 0.001;//体积移动步长
	//
	//mc相关参数
	int pointer = 0;//定义当前抽样对象
	int accept_x = 0;//位移接受数
	int accept_theta = 0;//旋转接受数
	int change_step = 100 * N;//调整delta的间隔次数,100个MC步
	double accept_min = 0.08 * change_step;//最小接受率
	double accept_max = 0.12 * change_step;//最大接受率
	double delta_x = sqrt(V - N);//初始化delta//????????????????????
	double delta_theta = constants::pi / 8;
	//其他参数
	long int current_squeez = 0;//记录上一次packing_fraction增大0.01时的步数，用来判断是否已经达到平衡，可以输出体系信息
	bool npt = true;//控制npt扩张的开关
	double pkf_point = 0.25;//控制packingfraction输出的点
	ofstream structure("structure.txt");
	ofstream p_observe("p.txt");
	//ofstream sus_observe("1111.txt");
	
	ofstream final1("final.dump");


	std::cout << "初始压强： " << P << " pkf_point:" << pkf_point << endl;
	cout << "最终压强为: " << P_end << " annealing_step: " << annealing_step << endl;
	//std::cout << "N: " << N << " R_out: " << R_out << " R_in： " << R_in << endl;
	


	//MC主循环
	int ci = 0;
	long int i = 0;//循环计步器
	long int P_i = 0;//退火计步器
	int timestep = 0;
	int p_step = 0;
	//while (P <= P_end)
	int cycle = 10;//尝试在压强为0.1下跑平衡，循环参数
	int cycle_i = 0;//统计

	double acc_xi = 0;//统计接受率
	double acc_thetai = 0;

	while (P <= P_end)
	{

		i++;
		//随机选点
		pointer = floor(dis(gen) * N);
		//尝试移动(平动转动抽取一种)7.16尝试，抽取顺序
		if (dis(gen) < 0.5)//先平移
		{
			if (attempt_move_x(pointer, delta_x)) accept_x++;
			if (attempt_move_theta(pointer, delta_theta)) accept_theta++;
		}
		else//先转动
		{
			if (attempt_move_theta(pointer, delta_theta)) accept_theta++;
			if (attempt_move_x(pointer, delta_x)) accept_x++;
		}

		
		//调整delta范围
		if (i % change_step == 0)//隔change_step步根据接受率调整一次delta_x,并且输出一些信息来观测模拟
		{
			if (accept_x < accept_min)//过小/2
			{
				
				delta_x *= 0.95;
			}
			else if (accept_x > accept_max)//过大*2
			{
				delta_x *= 1.15;
				if (delta_x > R_out)delta_x = R_out;
			}
			acc_xi = accept_x;
			//cout << "此时位置接受率是：" << 100 * accept_x / change_step << "%" << endl;
			accept_x = 0;//重置接受数
		}
		if (i % change_step == 0)//隔一百步根据接受率调整一次delta_theta,并且输出一些信息来观测模拟
		{
			if (accept_theta < accept_min)//过小/2
			{
				delta_theta *= 0.95;
			}
			else if (accept_theta > accept_max)//过大*2
			{
				delta_theta *= 1.15;
				if (delta_theta > constants::pi) delta_theta = constants::pi;
			}
			acc_thetai = accept_theta;
			//cout <<"此时角度接受率是：" << 100 * accept_theta / change_step <<"%"<< endl;
			accept_theta = 0;//重置接受数
		}


		if (npt == true)//npt进行的情况
		{
			P_i++;
			//——————————————压强退火——————————————————————————————————//
			if (P_i % (annealing_step * N) == 0)
			{
				double r = particles[pointer].radius;
				double packing_fraction_now = N * (particles[pointer].length * r * 2 + r * r * constants::pi) / (R_out * R_out - R_in * R_in) / constants::pi;
				cout << "进度是：" << cycle_i * 100 / cycle << "%" << endl;
				cout << "Current Packing Fraction is :" << packing_fraction_now << ", P = " << P << endl;
				//cout << "此时位置接受率是：" << 100 * acc_xi / (change_step) << "%" << "位置移动步长：" << delta_x << endl;
				//cout << "此时角度接受率是：" << 100 * acc_thetai / (change_step) << "%" << "角度移动步长：" << delta_theta << endl;
				acc_xi = 0;
				acc_thetai = 0;

				/*if (packing_fraction_now > 0.29)cycle = 100;
				if (packing_fraction_now > 0.29 && packing_fraction_now < 0.291)cout << "pf=0.29,此后压缩慢十倍" << endl;*/

				output(p_observe, p_step++);
				cycle_i++;
			}
			if (P_i % (annealing_step * N * cycle) == 0)
			{

				P += annealing_interval;
				cycle_i = 0;
			}


			//———————————npt蒙卡中，每一步都判断是否进行扩大，扩大后隔1万步平衡输出一次体系信息——————//
			if (dis(gen) < 1.0 / double(N + 1) && npt)
			{

				double save_l = particles[pointer].length;//保存扩大之前的边长，如果扩大失败就恢复
				double save_r = particles[pointer].radius;
				double delta_ln = delta_v * (dis(gen) - 0.5);//体积V在ln空间的位移
				
				step_v++;//体积变化步数+1

				//扩大边长,和体积的变化是相反的
				double new_l = save_l * exp(-delta_ln / 2);
				double new_r = save_r * exp(-delta_ln / 2);
				for (int k = 0; k < N; k++)
				{
					particles[k].modify_size(new_l, new_r);
				}

				//判断体积变化之后是否会导致重叠，注意只有在delta_ln小于零，即体积减小，粒子变大的时候才判断，粒子变小的时候百分百不重叠
				//定义一个判断是否重叠的信号,默认不重叠。
				bool flag = false;
				if (delta_ln < 0)//体积减小，判断一下会不会发生重叠
				{
					flag = if_overlap_sys();//判断整个体系是否存在重叠
				}
				if (flag)//如果重叠了，恢复原状态
				{
					for (int k = 0; k < N; k++)
					{
						particles[k].modify_size(save_l, save_r);
					}
				}
				else//没重叠，计算体积变化接受率并决定最终是否变化体积
				{
					double V_n = V * exp(delta_ln);//体积变化后的实际大小
					double acc = min(1.0, exp(-1 * beta * (P * (V_n - V) - (N + 1) * delta_ln / beta)));//计算接受概率
					//cout << "接受率：" << acc << endl;
					//如果抽到接受，正式改变体积
					if (dis(gen) < acc)
					{
						//output(sus_observe, accept_v);
						
						accept_v++;
						double r = particles[pointer].radius;
						packing_fraction = N * (particles[pointer].length * r * 2 + r * r * constants::pi) / (R_out * R_out - R_in * R_in) / constants::pi;
						/*std::cout << "npt调整粒子" << ", P = " << P<<endl;*/
						//cout << "npt调整粒子，半径：" << particles[pointer].radius << "；棒长：" << particles[pointer].length << endl;
						 // 检查 packing_fraction 是否超过0.95
						//当packing_fraction 大于等于0.75，跳出循环，转计算NVT
						if (packing_fraction >= 0.75)
						{
							//记录现有构型，作为计算H_out的初始化构型
							output(final1, 0);

							break; // 跳出while循环
						}
						if (packing_fraction >= pkf_point)//每1%的packing_fraction增加输出一次,每输出依次pkf增大0.01
						{
							current_squeez = i;
							pkf_point += 0.01;//增大1%再输出
							npt = false;//大于0.5的时候，停止压缩准备输出平衡信息
						}
					}
					//如果没抽到，就恢复原状
					else
					{
						for (int k = 0; k < N; k++)
						{
							particles[k].modify_size(save_l, save_r);
						}
					}
				}
				//动态设置体积变化步长
				if ((step_v) % 100 == 0)//隔一百步根据接受率调整一次delta_v,并且输出一些信息来观测模拟
				{
					if (accept_v < 20)//过小/2
					{
						delta_v *= 0.95;
					}
					else if (accept_v > 50)//过大*2
					{
						delta_v *= 1.15;
					}
					accept_v = 0;//重置接受数
				}
			}
		}
		else//npt关闭，需要输出平衡构象信息的时候
		{
			//——————————————平衡信息输出————————————//
			if ((i - current_squeez) % (annealing_step * N / 5) == 0)//平衡后输出，平衡时间为annealing step个MC步
			{
				//std::cout << "Current Packing Fraction is :" << packing_fraction << ", P = " << P << "，npt调整粒子后，nvt跑平衡" << endl;
				output(structure, timestep++);

				if (i - current_squeez == annealing_step * N)
				{
					npt = true;
					std::cout << "Current Packing Fraction is :" << packing_fraction << ", P = " << P << "，npt调整粒子后，nvt跑平衡" << endl;
				}
			}
		

		}


	}
	//最后输出一次
	std::cout << "finally Packing Fraction is :" << packing_fraction << endl;
	//std::cout << "棒长" << particles[pointer].length << endl;
	std::cout << "外径棒长比：" << R_out / particles[pointer].length << endl;
	output(structure, timestep++);
}

bool System::CheckBoundary(const RigidRod& rod) {
	double effective_outer = R_out - rod.radius;
	double effective_inner = R_in + rod.radius;
	auto p1 = rod.end_point[0];
	auto p2 = rod.end_point[1];
	const double r_sq = effective_inner * effective_inner;
	const double R_sq = effective_outer * effective_outer;

	// 端点必须在有效区域内
	return (p1.x * p1.x + p1.y * p1.y < r_sq) ||
		(p1.x * p1.x + p1.y * p1.y > R_sq) ||
		(p2.x * p2.x + p2.y * p2.y < r_sq) ||
		(p2.x * p2.x + p2.y * p2.y > R_sq) ||
		(rod.center.x * rod.center.x + rod.center.y * rod.center.y < r_sq) ||
		(rod.center.x * rod.center.x + rod.center.y * rod.center.y > R_sq);
	/*return 	(p1.x * p1.x + p1.y * p1.y > R_sq) || (p2.x * p2.x + p2.y * p2.y > R_sq) ||
		(rod.center.x * rod.center.x + rod.center.y * rod.center.y > R_sq);*/
}

bool System::if_overlap_unit(int pointer)
{
	//粒子之间重叠判断
	for (int j = 0; j < N; j++)
	{
		if (j == pointer) continue;
		if (CheckCollision(particles[j], particles[pointer])) return true;
	}
	//边界重叠判断
	if (CheckBoundary(particles[pointer])) return true;
	//无重叠返回false
	return false;
}

int System::if_overlap_unit_answer(int pointer)
{
	//粒子之间重叠判断
	for (int j = 0; j < N; j++)
	{
		if (j == pointer) continue;
		if (CheckCollision(particles[j], particles[pointer])) return j;
	}
	//边界重叠判断
	if (CheckBoundary(particles[pointer])) return 2;//重叠返回1
	//无重叠返回false
	return -1;
}

bool System::if_overlap_sys()
{
	for (int i = 0; i < N; i++)
	{
		for (int j = i + 1; j < N; j++)
		{
			if (CheckCollision(particles[i], particles[j])) return true;
		}
		if (CheckBoundary(particles[i])) return true;
	}
	return false;
}

bool System::attempt_move_x(int pointer, double delta_x)
{
	//保留数据准备重叠后恢复
	double save_x = particles[pointer].center.x;
	double save_y = particles[pointer].center.y;

	//先尝试平动，且计算移动后所在分区
	double theta_x = dis(gen) * constants::pi * 2;
	double move_r = dis(gen) * delta_x;
	particles[pointer].move_center(save_x + move_r * cos(theta_x), save_y + move_r * sin(theta_x));

	//判断是否有重叠
	bool flag_x = if_overlap_unit(pointer);

	if (flag_x == false)//说明没重叠
	{
		return true;
	}
	else//重叠了就恢复原状态
	{
		particles[pointer].move_center(save_x, save_y);
		//if (if_overlap_unit(pointer)) std::cout << "复原之后还是重叠" << endl;
		return false;
	}
}

bool System::attempt_move_theta(int pointer, double delta_theta)
{
	//保留数据准备重叠后恢复
	double save_theta = particles[pointer].theta;

	//先尝试平动，且计算移动后所在分区
	double theta_ = fmod(particles[pointer].theta + (dis(gen) - 0.5) * delta_theta, constants::pi);
	particles[pointer].move_theta(theta_);

	//判断是否有重叠
	bool flag_x = if_overlap_unit(pointer);

	if (flag_x == false)//说明没重叠
	{
		return true;
	}
	else//重叠了就恢复原状态
	{
		particles[pointer].move_theta(save_theta);
		return false;
	}
}

void System::init_free_energy()
{
	if (particles) {
		delete[] particles;
		particles = nullptr;
	}
	/*this->dump_filename = dump_filename;
	this->target_timestep = target_timestep;
	this->k_x_max = k_x_max;
	this->k_theta_max = k_theta_max;
	this->P = P;*/
	//cout << "Reference dump file: " << reference_dump_filename << endl;  // 调试输出
	ifstream dump_file(dump_filename);
	if (!dump_file) {
		cerr << "Error:Cannot open dump file:' " << dump_filename << " ' " << endl;
		throw runtime_error("Dump file not found!");

	}

	string line;
	bool found_target = false;

	while (getline(dump_file, line)) {
		//查找TIMESTEP行
		if (line.find("ITEM: TIMESTEP") != string::npos) {
			//// 读取timestep值
			getline(dump_file, line);
			int current_timestep = stoi(line);

			if (current_timestep == target_timestep)
			{
				found_target = true;
				cout << "Found target timestep: " << target_timestep << endl;
				break;
			}
		}
	}
	if (!found_target) {
		cerr << "Error: Target timestep " << target_timestep << " not found in dump file! " << endl;
		throw runtime_error("Target timestep not found!");

	}

	//重新定位文件指针到timestep行的开始
	dump_file.clear();
	dump_file.seekg(0);

	//再次查找并读取目标帧
	found_target = false;
	int particle_count = 0;
	double box_size = 0.0;

	while (getline(dump_file, line)) {
		if (line.find("ITEM: TIMESTEP") != string::npos) {
			getline(dump_file, line);
			int current_timestep = stoi(line);

			if (current_timestep == target_timestep) {
				getline(dump_file, line);//// ITEM: NUMBER OF ATOMS
				getline(dump_file, line);
				particle_count = stoi(line) - 1;

				//读取盒子大小（二维受限圆）
				getline(dump_file, line);

				//读取x方向盒子边界
				getline(dump_file, line);
				istringstream box_stream(line);
				double x_min, x_max;
				box_stream >> x_min >> x_max;

				//计算R_out（圆半径），圆心在（0，0）处
				box_size = max(abs(x_min), abs(x_max));

				//跳过y和z方向
				getline(dump_file, line);
				getline(dump_file, line);

				//跳过ATOM表头
				getline(dump_file, line);

				found_target = true;
				break;


			}
		}

	}
	if (!found_target) {
		throw runtime_error("Failed to parse target framel!");

	}



	//初始化粒子数组
	N = particle_count;
	R_in = 0.0;
	R_out = box_size;
	//P = 0.01;//后续可改

	//分配并设置粒子数组
	RigidRod* particles1 = new RigidRod[particle_count];




	//读取粒子数据
	int particle_index = 0;
	for (int i = 0; i < particle_count; i++) {
		if (!getline(dump_file, line)) {
			cerr << "Error: Unexpected end of file while reading particles!" << endl;
			break;
		}

		istringstream particle_stream(line);
		int id, type;
		double x, y, z, theta;
		double radius, length, dummy1;
		double q1, q2, q3, q4;
		int lap;

		//解析粒子行
		if (particle_stream >> id >> type >> x >> y >> z >> theta >> radius >> length >> dummy1 >> q1 >> q2 >> q3 >> q4 >> lap) {

			//只处理type1的粒子
			if (type == 1) {

				particles1[particle_index] = RigidRod(x, y, theta, length, radius);
				particle_index++;

				// 调试输出
				if (particle_index <= 3) {
					cout << "Loaded particle " << particle_index << ": "
						<< "x=" << x << ", y=" << y
						<< ", theta=" << theta
						<< ", length=" << length
						<< ", radius=" << radius << endl;
				}
			}
			else {
				cout << "Warning: Skipping non-rod particle (type=" << type << ")" << endl;
			}
		}
		else {
			cerr << "Warning: Failed to parse particle line: " << line << endl;
		}
	}



	// 更新实际的粒子数量
	if (particle_index != particle_count) {
		N = particle_index;
		cout << "Note: Loaded " << particle_index << " particles instead of "
			<< particle_count << endl;
	}
	double l = particles1[0].length;
	double r = particles1[0].radius;

	particles = particles1;

	dump_file.close();

	target_packing_fraction = N * (l * r * 2 + r * r * constants::pi) /
		((R_out * R_out - R_in * R_in) * constants::pi);


	// 使用setter设置初始压强
	//P = 0.01;  // 使用setter而不是直接访问

	// 使用getter输出信息
	cout << "FreeEnergyMode: Initialization complete." << endl;
	cout << "  Particles: " << N << endl;
	cout << "  Box size (R_out): " << R_out << endl;
	cout << "  Initial pressure: " << P << endl;
}

void System::load_reference_configuration() {
	if (reference_positions) {
		delete[] reference_positions;
		reference_positions = nullptr;
	}
	if (reference_thetas) {
		delete[] reference_thetas;
		reference_thetas = nullptr;
	}

	//参考构型和初始构型一致
	ifstream dump_file(dump_filename);
	if (!dump_file) {
		cerr << "Error: Cannot open dump file: '" << dump_filename << "'" << endl;
		throw runtime_error("Dump file not found!");
	}

	string line;
	bool found_target = false;
	int particle_count = 0;
	double box_size = 0.0;

	// 查找目标时间步
	while (getline(dump_file, line)) {
		if (line.find("ITEM: TIMESTEP") != string::npos)
		{
			getline(dump_file, line);
			int current_timestep = stoi(line);

			if (current_timestep == target_timestep) {
				found_target = true;

				// 读取粒子数量
				getline(dump_file, line); // ITEM: NUMBER OF ATOMS
				getline(dump_file, line);
				particle_count = stoi(line) - 1; // 减1排除中心小圆

				// 读取盒子大小（二维受限圆）
				getline(dump_file, line); // ITEM: BOX BOUNDS

				// 读取x方向盒子边界
				getline(dump_file, line);
				istringstream box_stream(line);
				double x_min, x_max;
				box_stream >> x_min >> x_max;

				// 计算R_out（圆半径），圆心在（0，0）处
				box_size = max(abs(x_min), abs(x_max));

				// 跳过y和z方向
				getline(dump_file, line);
				getline(dump_file, line);

				// 跳过ATOM表头
				getline(dump_file, line);

				break;
			}
		}
	}

	if (!found_target) {
		cerr << "Error: Target timestep " << target_timestep << " not found!" << endl;
		throw runtime_error("Target timestep not found");
	}

	// 分配内存
	reference_positions = new Vec2[particle_count];
	reference_thetas = new double[particle_count];

	// 分配参考粒子数组（如果需要）
	// RigidRod* reference_particles = new RigidRod[particle_count];

	// 读取粒子数据
	int reference_index = 0;
	for (int i = 0; i < particle_count; i++) {
		if (!getline(dump_file, line)) {
			cerr << "Error: Unexpected end of file while reading particles!" << endl;
			break;
		}

		istringstream particle_stream(line);
		int id, type;
		double x, y, z, theta;
		double radius, length, dummy1;
		double q1, q2, q3, q4;
		int lap;

		// 解析粒子行
		if (particle_stream >> id >> type >> x >> y >> z >> theta
			>> radius >> length >> dummy1 >> q1 >> q2 >> q3 >> q4 >> lap) {

			// 只处理type1的粒子
			if (type == 1) {
				// 存储参考位置和角度
				reference_positions[reference_index] = { x, y };
				reference_thetas[reference_index] = theta;

				// 如果需要参考粒子数组，可以这样创建
				// reference_particles[reference_index] = RigidRod(x, y, theta, length, radius);

				reference_index++;

				// 调试输出前几个粒子
				if (reference_index <= 3) {
					cout << "Loaded reference particle " << reference_index << ": "
						<< "x=" << x << ", y=" << y
						<< ", theta=" << theta
						<< ", length=" << length
						<< ", radius=" << radius << endl;
				}
			}
			else {
				cout << "Warning: Skipping non-rod particle in reference (type=" << type << ")" << endl;
			}
		}
		else {
			cerr << "Warning: Failed to parse reference particle line: " << line << endl;
		}
	}

	// 检查实际读取的粒子数量
	if (reference_index != particle_count) {
		// 如果实际读取的粒子数量不一致，重新分配数组
		Vec2* new_positions = new Vec2[reference_index];
		double* new_thetas = new double[reference_index];

		for (int i = 0; i < reference_index; i++) {
			new_positions[i] = reference_positions[i];
			new_thetas[i] = reference_thetas[i];
		}

		delete[] reference_positions;
		delete[] reference_thetas;

		reference_positions = new_positions;
		reference_thetas = new_thetas;

		particle_count = reference_index;

		cout << "Note: Loaded " << reference_index
			<< " reference particles instead of expected " << particle_count << endl;
	}

	dump_file.close();
	reference_loaded = true;

	// 设置参考系统的R_out
	// 注意：这里可能需要根据实际情况设置R_in和R_out
	// 假设参考构型与当前系统使用相同的盒子大小
	// 如果不同，需要从dump文件读取并存储
	// reference_R_out = box_size;
	// reference_R_in = 0.0; // 根据实际情况调整

	cout << "Reference configuration loaded with " << particle_count << " particles." << endl;
	cout << "Reference box size (R_out): " << box_size << endl;
}

void System::mc_nvt_fe(int annealing_step, int beta1)

{



	//大循环的控制
	double k_x_min = 1e-6;
	double k_theta_min = 1e-6;
	double k_x = 0;
	double k_theta = 0;
	double zeta0 = k_x_min / k_x_max;//
	double zeta_end = k_x_max / k_x_max;
	double zeta = zeta0;

	k_x = zeta * k_x_max;
	k_theta = zeta * k_theta_max;

	double eta0 = log10(zeta0);
	double eta_end = log10(zeta_end);
	double delta_eta = 0.1;
	double eta = eta0;//初始化//从-4到4，每次增加0.1取一个点，一共90个点

	
	double ln_k_x = log10(k_x);//以自然底数为底


	int record_progress = 0;//记录进度
	double all_progress = (eta_end - eta0) / delta_eta;//总长度
	//cout << " all_progress:" << all_progress << endl;


	////过程均方位移
	//ofstream process_MSD_dump("process_MSD.dump");
	//
	////构型随劲度系数的变化
	//ofstream k_dump("k_out.dump");
	////自由能随劲度系数的变化
	//ofstream H_file("H_out.dump");
	////ofstream guocheng_file("guocheng_out.dump");

	// 改为动态文件名：
	 // 输出文件使用 base_name 构造
	ofstream process_MSD_dump("MSD" + to_string(beta1) + ".dump");
	ofstream k_dump("k_out" + to_string(beta1) + ".dump");
	ofstream H_file("H_out" + to_string(beta1) + ".dump");
	
	
	cout << "开始自由能模式模拟:" << endl;
	cout << "总步数: " << annealing_step << endl;

	// 计数器
	int sample_times = 0;	//记录 H 的采集次数
	int sample_times_total = annealing_step / 50;	//记录 H 的采集次数=double(annealing_step/change_step)
	int k_out_step = 0;//用于输出snapshot
	//int k_out_step1 = 0;//用于输出snapshot

	//--------------------------------------------------------------初始化-----------------------------------------------------------------------

	// 初始能量计算
	double initial_energy = calculate_spring_energy(k_x, k_theta);
	cout << "初始总弹簧势能: " << initial_energy << endl;


	//-----------------------------------------------------------退劲度系数---------------------------------------------------------------------------
	cout << "\n=== Starting Free Energy MC-NVT Simulation ===" << endl;
	cout << "Annealing steps: " << annealing_step << endl;

	while (eta <= eta_end)
	{
		record_progress++;

		//cout << "Target packingfraction: " << pf_end << endl;
		//调整前面的步长，使得在弹簧变得足够硬之前跑到参考构型
		//annealing_step = annealing_step_fe;
		//if (zeta < exp(0))annealing_step *= 10;


		//1.跑npt，总步数annealing_step个MCS缓慢退k
		mc_nvt_fe_pure(k_x, k_theta, annealing_step);


		//2.跑足够步数后，认为其缓慢变化，到达该k下平衡，进行自由能计算dH,输出均方位移
		double H_total = 0;
		double accum_center = 0.0;
		double accum_theta = 0.0;
		while (++sample_times <= sample_times_total) //采集sample_times_total=annealing_step/change_step次 2千次
		{
			// 每次采样间隔 1/10 平衡步
			mc_nvt_fe_pure(k_x, k_theta, annealing_step / sample_times_total);

			// 计算 H

			H_total += calculate_spring_energy(k_x, k_theta);


			////输出均方位移,每100步输出一次//用于验证lambda=10-4和lambda=0的区别
			//write_center_and_theta_MSD(process_MSD_dump, sample_times);
			//对均方位移做时间系综
			double instant_center = compute_position_msd();
			double instant_theta = compute_theta_msd();

			accum_center += instant_center;
			accum_theta += instant_theta;


		}
		//用于观察均方位移和劲度系数的关系
		double avg_center_msd = accum_center / sample_times_total;
		double avg_theta_msd = accum_theta / sample_times_total;
		process_MSD_dump << ln_k_x << " " << k_x << " " << k_theta << " " << avg_center_msd << " " << avg_theta_msd << " " << k_x * avg_center_msd + k_theta * avg_theta_msd << endl;
		//write_center_and_theta_MSD(process_MSD_dump, ln_k_x, k_x);

		//输出k_x ，k_theta ，H_total 为后续积分做准备
		//the newest add average to particles
		double H_total_avg = H_total / sample_times_total/N;
		H_file << eta << " " << H_total_avg << " " << endl;
		sample_times = 0;


		// 3. 输出构型以及中间信息

		//double h = calculate_spring_energy(k_x, k_theta);
		if (record_progress % 10 == 0)
		{
			cout << "进度：" << 100 * record_progress / all_progress << "%" << endl;
			//cout << "Current H =" << h << ", k_x = " << k_x << ", k_theta = " << k_theta << endl;
		}
		//output_guocheng(guocheng_file, k_out_step1++);
		output(k_dump, k_out_step++);



		// 4. 增强弹簧势
		eta += delta_eta;
		zeta = pow(10, eta);
		k_x = zeta * k_x_max;
		ln_k_x = log10(k_x);
		k_theta = zeta * k_theta_max;



	}

	// 最终输出(输出能量需要做100次系综平均)
	double inter_final_enery = 0;
	for (int i = 0; i < 100; i++)
	{
		mc_nvt_fe_pure(k_x, k_theta, 10);
		inter_final_enery += calculate_spring_energy(k_x, k_theta);


	}

	// 最终输出
	double r = particles[0].radius;
	double l = particles[0].length;
	double final_packing_fraction = N * (l * r * 2 + r * r * constants::pi) /
		((R_out * R_out - R_in * R_in) * constants::pi);
	double final_energy = inter_final_enery / 100;

	cout << "模拟结束" << endl;
	cout << "最终堆积分数: " << final_packing_fraction << endl;
	cout << "最终弹簧势能: " << final_energy << endl;
	cout << "能量变化final_energy - initial_energy: " << final_energy - initial_energy << endl;

	// 输出最终结构
	output(k_dump, k_out_step++);
	//output_guocheng(guocheng_file, k_out_step1++);

	H_file.close();
	k_dump.close();
	process_MSD_dump.close();

}

//自由能预备阶段
double System::calculate_position_energy_for_particle(int index, double k_x) {
	if (!reference_loaded) return 0.0;

	double dx = particles[index].center.x - reference_positions[index].x;
	double dy = particles[index].center.y - reference_positions[index].y;

	return  k_x * (dx * dx + dy * dy);
}

// 计算单个粒子的角度弹簧势能
double System::calculate_angular_energy_for_particle(int index, double k_theta) {
	if (!reference_loaded) return 0.0;

	double dtheta = particles[index].theta - reference_thetas[index];

	// 1. 先将dtheta对π取模，得到[-π, π)范围
	dtheta = fmod(dtheta, constants::pi);

	//// 2. 调整到[-π/2, π/2]范围
	//if (dtheta > constants::pi / 2) {
	//	dtheta -= constants::pi;
	//}
	//else if (dtheta < -constants::pi / 2) {
	//	dtheta += constants::pi;
	//}

	// 使用 sin^2(θ) 形式
	return k_theta * sin(dtheta) * sin(dtheta);
}

// 计算单个粒子的总弹簧势能
double System::calculate_particle_spring_energy(int index, double k_x, double k_theta) {
	return calculate_position_energy_for_particle(index, k_x) +
		calculate_angular_energy_for_particle(index, k_theta);
}

// 计算总弹簧势能
double System::calculate_spring_energy(double k_x, double k_theta) {
	if (!reference_loaded) return 0.0;

	double total_energy = 0.0;
	for (int i = 0; i < N; i++) {
		total_energy += calculate_particle_spring_energy(i, k_x, k_theta);
	}
	return total_energy;
}
//尝试平移
bool System::attempt_move_x_fe(int pointer, double delta_x, double k_x)
{
	//保留数据准备重叠后恢复
	double save_x = particles[pointer].center.x;
	double save_y = particles[pointer].center.y;
	double old_position_energy = calculate_position_energy_for_particle(pointer, k_x);

	//先尝试平动，且计算移动后所在分区
	double theta_x = dis(gen) * constants::pi * 2;
	double move_r = dis(gen) * delta_x;
	particles[pointer].move_center(save_x + move_r * cos(theta_x), save_y + move_r * sin(theta_x));

	//判断是否有重叠
	bool flag_x = if_overlap_unit(pointer);

	if (flag_x == true)//说明重叠
	{
		//恢复原状态
		particles[pointer].move_center(save_x, save_y);

		return false;
	}
	else//不重叠尝试移动
	{
		//match_particles_to_reference();//每次移动之后，计算势能之间，先匹配粒子
		double new_position_energy = calculate_position_energy_for_particle(pointer, k_x);
		double delta_energy = new_position_energy - old_position_energy;
		// Metropolis准则
		if (delta_energy <= 0) {

			return true;


		}
		else {

			if (dis(gen) < exp(-beta * delta_energy)) {

				return true;

			}
			else {
				// 恢复原始状态
				particles[pointer].move_center(save_x, save_y);
				return false;
			}

		}
	}
}

//尝试旋转
bool System::attempt_move_theta_fe(int pointer, double delta_theta, double k_theta)
{
	//保留数据准备重叠后恢复
	double save_theta = particles[pointer].theta;
	double old_angular_energy = calculate_angular_energy_for_particle(pointer, k_theta);

	//先尝试平动，且计算移动后所在分区
	double theta_ = fmod(particles[pointer].theta + (dis(gen) - 0.5) * delta_theta, constants::pi);
	particles[pointer].move_theta(theta_);

	//判断是否有重叠
	bool flag_x = if_overlap_unit(pointer);

	if (flag_x == false)//说明没重叠
	{
		// 计算新的弹簧势能（仅角度部分）
		//match_particles_to_reference();//每次移动之后，计算势能之间，先匹配粒子
		double new_angular_energy = calculate_angular_energy_for_particle(pointer, k_theta);
		double delta_energy = new_angular_energy - old_angular_energy;

		// Metropolis准则
		if (delta_energy <= 0)
		{

			return true;

		}
		else
		{
			if (dis(gen) < exp(-beta * delta_energy)) {

				return true;

			}
			else {
				// 恢复原始状态
				particles[pointer].move_theta(save_theta);
				return false;
			}
		}
	}
	else//重叠了就恢复原状态
	{
		particles[pointer].move_theta(save_theta);
		return false;
	}
}
//专为自由能而写的nvt
bool System::mc_nvt_fe_pure(double k_x, double k_theta, int annealing_step)
{
	//mc相关参数
	int pointer = 0;//定义当前抽样对象
	int accept_x = 0;//位移接受数
	int accept_theta = 0;//旋转接受数
	int change_step = 100 * N;//调整delta的间隔次数,100个MC步
	double accept_min = 0.08 * change_step;//最小接受率
	double accept_max = 0.12 * change_step;//最大接受率

	//初始化，后续会调整
	delta_x = min(0.1, 0.5 / sqrt(k_x));
	delta_theta = constants::pi / 8;
	//int snapshot1_lambda0 = 0;

	//ofstream process_MSD_dump("process10-4_MSD.dump");
	//ofstream init_MSD_dump("init_MSD.dump");
	//ofstream output1("snapshot1_lambda0.dump");


	for (int i = 0; i < annealing_step * N; i++)
	{
		pointer = floor(dis(gen) * N);
		//尝试移动(平动转动抽取一种)7.16尝试，抽取顺序
		if (dis(gen) < 0.5)//先平移
		{
			if (attempt_move_x_fe(pointer, delta_x, k_x)) accept_x++;
			if (attempt_move_theta_fe(pointer, delta_theta, k_theta)) accept_theta++;
		}
		else//先转动
		{
			if (attempt_move_theta_fe(pointer, delta_theta, k_theta)) accept_theta++;
			if (attempt_move_x_fe(pointer, delta_x, k_x)) accept_x++;
		}


		//调整delta范围
		if (i % change_step == 0)//隔change_step步根据接受率调整一次delta_x,并且输出一些信息来观测模拟
		{
			if (accept_x < accept_min)//过小/2
			{
				delta_x *= 0.95;
			}
			else if (accept_x > accept_max)//过大*2
			{
				delta_x *= 1.15;
				if (delta_x > R_out)delta_x = R_out;
			}
			//acc_xi = accept_x;
			//cout << "此时位置接受率是：" << 100 * accept_x / change_step  << "%，" << "delta_x :" << delta_x << endl;
			accept_x = 0;//重置接受数
		}
		if (i % change_step == 0)//隔一百步根据接受率调整一次delta_theta,并且输出一些信息来观测模拟
		{
			if (accept_theta < accept_min)//过小/2
			{
				delta_theta *= 0.95;
			}
			else if (accept_theta > accept_max)//过大*2
			{
				delta_theta *= 1.15;
				if (delta_theta > constants::pi) delta_theta = constants::pi;
			}
			//acc_thetai = accept_theta;
			//cout <<"此时角度接受率是：" << 100 * accept_theta / change_step <<"%"<< endl;
			accept_theta = 0;//重置接受数
		}
		////输出MSD
		//if (i % change_step == 0)
		//{
		//	write_center_and_theta_MSD(process_MSD_dump, i);
	 //       //output(output1, snapshot1_lambda0++);

		//}


	}



	return true;
}

double System::compute_position_msd()
{
	double total_center_msd = 0.0;
	for (int i = 0; i < N; i++) {
		double dx = particles[i].center.x - reference_positions[i].x;
		double dy = particles[i].center.y - reference_positions[i].y;
		total_center_msd += dx * dx + dy * dy;
	}

	double avg_center_msd = total_center_msd / N;
	return avg_center_msd;

}
double System::compute_theta_msd()
{
	double total_theta_msd = 0.0;
	for (int i = 0; i < N; i++) {
		double dtheta = particles[i].theta - reference_thetas[i];
		//total_theta_msd += dtheta * dtheta;
		//according to paper:(sin(theta))^2
		total_theta_msd += sin(dtheta) * sin(dtheta);
	}

	double avg_theta_msd = total_theta_msd / N;
	return avg_theta_msd;
}
