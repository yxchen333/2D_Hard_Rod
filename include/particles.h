
#pragma once
#include<iostream>
#include<fstream>
#include <sstream>
#include <math.h>
#include<cmath>
#include<string>
#include <sys/stat.h>//用来创建文件夹
#include"random.h"
using namespace std;

namespace constants//存放所有全局常量
{
	const double pi = 3.1415926535898;
}

// 二维向量结构（支持球柱体计算）
struct Vec2
{
	double x, y;          // 当前位置
	Vec2 operator+(const Vec2& o) const { return { x + o.x, y + o.y }; }
	Vec2 operator-(const Vec2& o) const { return { x - o.x, y - o.y }; }
	double dot(const Vec2& o) const { return x * o.x + y * o.y; } // 点积
	double cross(const Vec2& o) const { return x * o.y - y * o.x; } // 叉积
	Vec2 rotate(double theta) const { // 向量旋转
		return { x * cos(theta) - y * sin(theta), x * sin(theta) + y * cos(theta) };
	}
	// 在 Vec2 结构体内添加
	Vec2 operator*(double scalar) const {
		return { x * scalar, y * scalar };//位置伸缩
	}
	double norm() const { return sqrt(x * x + y * y); }//模长
	Vec2 normalized() const { double n = norm(); return { x / n, y / n }; }
};

class vec
{
public:
	vec();//无参数初始化为全0
	vec(double dx, double dy);//初始化成二维向量，z值默认为0
	vec(double x, double y, double z);
	//向量求和
	vec operator+(const vec& b)
	{
		vec c;
		c.x = x + b.x;
		c.y = y + b.y;
		c.z = z + b.z;
		return c;
	}
	//向量差
	vec operator-(const vec& b)
	{
		vec c;
		c.x = x - b.x;
		c.y = y - b.y;
		c.z = z - b.z;
		return c;
	}
	//数乘
	vec operator*(const double k)
	{
		vec c;
		c.x = x * k;
		c.y = y * k;
		c.z = z * k;
		return c;
	}
	//叉乘
	vec operator*(const vec& b)
	{
		vec c;
		c.x = y * b.z - z * b.y;
		c.y = z * b.x - x * b.z;
		c.z = x * b.y - y * b.x;
		return c;
	}
	//投影到向量r对应的平面上
	vec pro_plane(vec& r)
	{
		vec c;
		vec n = r.normol();
		c = *this - n * this->dot(n);
		return c;
	}
	//归一化
	vec normol()
	{
		vec c;
		double mod = sqrt(x * x + y * y + z * z);
		c.x = x / mod;
		c.y = y / mod;
		c.z = z / mod;
		return c;
	}
	//点乘
	double dot(const vec& b)
	{
		return x * b.x + y * b.y + z * b.z;
	}
	//计算模长
	double mod()
	{
		return sqrt(x * x + y * y + z * z);
	}

	double x, y, z;
};

class RigidRod
{
public:
	~RigidRod(); // 析构函数
	RigidRod(const RigidRod& other); // 拷贝构造函数
	RigidRod& operator=(const RigidRod& other); // 拷贝赋值运算符
	RigidRod();//无参数的默认构造函数
	RigidRod(double x_, double y_, double theta_, double l_, double r_);//传入数据初始化
	void move_center(double x_, double y_);//
	void move_theta(double theta_);//
	void modify_size(double length_, double r_);
	//double* compute_quat();
	// 修改 compute_quat 签名
	void compute_quat(double q[4]);

	void GetEndpoints();//更新端点坐标

	friend class System;
	friend bool CheckCollision(const RigidRod& a, const RigidRod& b);
	friend bool CheckCollision_unit(const RigidRod& a, const RigidRod& b);

private:
	Vec2 center;//质心坐标,xy
	Vec2* end_point = nullptr;  // 类内初始化
	double theta;//直角边与y轴的夹角，从0到pi/2
	double length;
	double radius;
	// 存放链表相关信息。第一个元素代表前一个粒子的编号，第二个元素代表后一个粒子的编号，-1代表前面或后面没有粒子
	// 第三第四个元素代表该链表所对应的cell分区编号，对应到System类中的cell_list数组，但一般只有表头粒子的数据才有意义。
};

bool CheckCollision(const RigidRod& a, const RigidRod& b);

bool CheckCollision_unit(const RigidRod& a, const RigidRod& b);

