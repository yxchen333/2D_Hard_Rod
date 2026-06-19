#include"particles.h"

vec::vec()
{
    x = 0;
    y = 0;
    z = 0;
}

vec::vec(double dx, double dy)
{
    x = dx;
    y = dy;
    z = 0;
}

vec::vec(double dx, double dy, double dz)
{
    x = dx;
    y = dy;
    z = dz;
}

// 在 particles.cpp 中实现
RigidRod::~RigidRod() {
    delete[] end_point;
}
RigidRod::RigidRod(const RigidRod& other)
    : center(other.center), theta(other.theta), length(other.length), radius(other.radius) {
    end_point = new Vec2[2];
    end_point[0] = other.end_point[0];
    end_point[1] = other.end_point[1];
}
RigidRod& RigidRod::operator=(const RigidRod& other) {
    if (this != &other) {
        delete[] end_point; // 释放原有资源
        center = other.center;
        theta = other.theta;
        length = other.length;
        radius = other.radius;
        end_point = new Vec2[2];
        end_point[0] = other.end_point[0];
        end_point[1] = other.end_point[1];
    }
    return *this;
}

RigidRod::RigidRod() : end_point(nullptr) {
    center.x = 0; center.y = 0; theta = 0; radius = 0;
}

RigidRod::RigidRod(double x_, double y_, double theta_, double l_, double r_)
{
    center.x = x_;
    center.y = y_;
    theta = theta_;
    length = l_;
    radius = r_;
    end_point = new Vec2[2];
    GetEndpoints();
}

void RigidRod::GetEndpoints()
{
    Vec2 dir = Vec2{ 1, 0 }.rotate(theta) * (length / 2);
    end_point[0] = center - dir;
    end_point[1] = center + dir;
}

void RigidRod::compute_quat(double q[4])
{
   // double* q = new double[4];//四元数数组，分别代表w,x,y,z
    vec zaxis(cos(theta), sin(theta), 0);//z轴
    vec yaxis(0, 0, 1);
    vec xaxis = yaxis * zaxis;
    double M[3][3] = { {xaxis.x,yaxis.x,zaxis.x},{ xaxis.y,yaxis.y,zaxis.y },{xaxis.z,yaxis.z,zaxis.z} };//旋转矩阵
    q[0] = 0.5 * sqrt(M[0][0] + M[1][1] + M[2][2] + 1);
    q[1] = 0.5 * sqrt(M[0][0] - M[1][1] - M[2][2] + 1);
    q[2] = 0.5 * sqrt(-1 * M[0][0] + M[1][1] - M[2][2] + 1);
    q[3] = 0.5 * sqrt(-1 * M[0][0] - M[1][1] + M[2][2] + 1);
    double q_max = 0;
    for (int i = 0; i < 4; i++)//寻找最大的q值用于下一步计算，防止数值不稳
    {
        if (q[i] > q_max) q_max = q[i];
    }
    if (q_max == q[0])//
    {
        q[1] = (M[2][1] - M[1][2]) / (4 * q[0]);
        q[2] = (M[0][2] - M[2][0]) / (4 * q[0]);
        q[3] = (M[1][0] - M[0][1]) / (4 * q[0]);
    }
    else if (q_max == q[1])
    {
        q[0] = (M[2][1] - M[1][2]) / (4 * q[1]);
        q[2] = (M[1][0] + M[0][1]) / (4 * q[1]);
        q[3] = (M[0][2] + M[2][0]) / (4 * q[1]);
    }
    else if (q_max == q[2])
    {
        q[0] = (M[0][2] - M[2][0]) / (4 * q[2]);
        q[1] = (M[0][1] + M[1][0]) / (4 * q[2]);
        q[3] = (M[1][2] + M[2][1]) / (4 * q[2]);
    }
    else
    {
        q[0] = (M[1][0] - M[0][1]) / (4 * q[3]);
        q[1] = (M[0][2] + M[2][0]) / (4 * q[3]);
        q[2] = (M[1][2] + M[2][1]) / (4 * q[3]);
    }
    
}

void RigidRod::move_center(double x_, double y_)
{
    center.x = x_;
    center.y = y_;
    GetEndpoints();
}

void RigidRod::move_theta(double theta_)
{
    theta = theta_;
    GetEndpoints();
}

void RigidRod::modify_size(double length_, double r_)
{
    radius = r_;
    length = length_;
    GetEndpoints();
}

bool CheckCollision_unit(const RigidRod& a, const RigidRod& b) {
    //cout <<endl<< "开始一次单向判断" << endl;

    //分离轴测试，a粒子作为x轴和y轴，其范围固定,只需要确定b粒子的范围即可
    Vec2 axes[] = {
       (a.end_point[1] - a.end_point[0]).normalized(),                 // 线段A方向轴单位矢量
       Vec2{-(a.end_point[1].y - a.end_point[0].y), a.end_point[1].x - a.end_point[0].x}.normalized(), // 线段A法线轴单位矢量
    };
    //cout << "端点1坐标：" << a.end_point[0].x << ", " << a.end_point[0].y << endl;
    bool overlap = true;
    // 计算b的两个端点在a的两个轴上的投影（坐标）
    Vec2 b1{ (b.end_point[0] - a.center).dot(axes[0]), (b.end_point[0] - a.center).dot(axes[1]) };
    Vec2 b2{ (b.end_point[1] - a.center).dot(axes[0]), (b.end_point[1] - a.center).dot(axes[1]) };
    double b_xmin = min(b1.x, b2.x);
    double b_xmax = max(b1.x, b2.x);
    double b_ymin = min(b1.y, b2.y);
    double b_ymax = max(b1.y, b2.y);

    //a的投影范围
    Vec2 a1{ -a.length / 2 ,0 };
    Vec2 a2{ a.length / 2 ,0 };
    double a_xmin = -a.length / 2 - a.radius;
    double a_xmax = a.length / 2 + a.radius;
    double a_ymin = -a.radius;
    double a_ymax = a.radius;

    //初步分离轴测试
    //cout << "x轴是 (" << a_xmin << ", " << a_xmax << "), 被判断粒子的范围是 (" << b_xmin << ", " << b_xmax << ")" << endl;
    //cout << "y轴是 (" << a_ymin << ", " << a_ymax << "), 被判断粒子的范围是 (" << b_ymin << ", " << b_ymax << ")" << endl;
    if (a_xmax < b_xmin - b.radius || b_xmax + b.radius < a_xmin)//先x轴
    {
        //cout << "x轴没重叠" << endl;
        return false;
    }
    else if (a_ymax < b_ymin - b.radius || b_ymax + b.radius < a_ymin)//再y轴
    {
        //cout << "y轴没重叠" << endl;
        return false;
    }

    //圆形部分豁免(可能有bug，真想不出来了，投影法感觉不是最优解)

    if (b_xmax < a_xmin + a.radius)
    {
        if (b_ymin > 0 || b_ymax < 0)//左上角或者左下角圆对圆
        {
            if ((b1 - a1).norm() > a.radius + b.radius && (b2 - a1).norm() > a.radius + b.radius)
                return false;
        }
    }
    else if (b_xmin > a_xmax - a.radius)
    {
        if (b_ymin > 0 || b_ymax < 0)//右上角或者右下角圆对圆
        {
            if ((b1 - a2).norm() > a.radius + b.radius && (b2 - a2).norm() > a.radius + b.radius)
                return false;
        }
    }
    return true;
}

bool CheckCollision(const RigidRod& a, const RigidRod& b)
{
    if (CheckCollision_unit(a, b) && CheckCollision_unit(b, a)) return true;
    else return false;
}
