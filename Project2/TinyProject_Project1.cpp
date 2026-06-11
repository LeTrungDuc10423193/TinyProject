#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <cassert>
#include <stdexcept>
#include <algorithm>


//  CLASS: Vector
class Vector {
private:
    int     mSize;
    double* mData;

public:
    Vector(int size) : mSize(size) {
        assert(size > 0);
        mData = new double[mSize]();
    }
    Vector(const Vector& o) : mSize(o.mSize) {
        mData = new double[mSize];
        for (int i = 0; i < mSize; i++) mData[i] = o.mData[i];
    }
    ~Vector() { delete[] mData; }

    Vector& operator=(const Vector& o) {
        if (this == &o) return *this;
        delete[] mData;
        mSize = o.mSize;
        mData = new double[mSize];
        for (int i = 0; i < mSize; i++) mData[i] = o.mData[i];
        return *this;
    }
    Vector operator+(const Vector& o) const {
        assert(mSize == o.mSize);
        Vector r(mSize);
        for (int i = 0; i < mSize; i++) r.mData[i] = mData[i] + o.mData[i];
        return r;
    }
    Vector operator-(const Vector& o) const {
        assert(mSize == o.mSize);
        Vector r(mSize);
        for (int i = 0; i < mSize; i++) r.mData[i] = mData[i] - o.mData[i];
        return r;
    }
    Vector operator*(double s) const {
        Vector r(mSize);
        for (int i = 0; i < mSize; i++) r.mData[i] = mData[i] * s;
        return r;
    }
    double operator*(const Vector& o) const {  // dot product
        assert(mSize == o.mSize);
        double sum = 0;
        for (int i = 0; i < mSize; i++) sum += mData[i] * o.mData[i];
        return sum;
    }
    Vector operator-() const {
        Vector r(mSize);
        for (int i = 0; i < mSize; i++) r.mData[i] = -mData[i];
        return r;
    }
    double& operator[](int i) {
        assert(i >= 0 && i < mSize);
        return mData[i];
    }
    double& operator()(int i) {
        assert(i >= 1 && i <= mSize);
        return mData[i - 1];
    }
    double operator()(int i) const {
        assert(i >= 1 && i <= mSize);
        return mData[i - 1];
    }
    int    size() const { return mSize; }
    double norm() const {
        double s = 0;
        for (int i = 0; i < mSize; i++) s += mData[i] * mData[i];
        return std::sqrt(s);
    }
    friend Vector operator*(double s, const Vector& v) { return v * s; }
    friend std::ostream& operator<<(std::ostream& os, const Vector& v) {
        os << "[";
        for (int i = 0; i < v.mSize; i++) {
            os << v.mData[i];
            if (i < v.mSize - 1) os << ", ";
        }
        return os << "]";
    }
};


//  CLASS: Matrix
class Matrix {
private:
    int      mNumRows, mNumCols;
    double** mData;

    void allocate() {
        mData = new double*[mNumRows];
        for (int i = 0; i < mNumRows; i++)
            mData[i] = new double[mNumCols]();
    }
    void deallocate() {
        for (int i = 0; i < mNumRows; i++) delete[] mData[i];
        delete[] mData;
    }

public:
    Matrix(int r, int c) : mNumRows(r), mNumCols(c) {
        assert(r > 0 && c > 0); allocate();
    }
    Matrix(const Matrix& o) : mNumRows(o.mNumRows), mNumCols(o.mNumCols) {
        allocate();
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            mData[i][j] = o.mData[i][j];
    }
    ~Matrix() { deallocate(); }

    Matrix& operator=(const Matrix& o) {
        if (this == &o) return *this;
        deallocate();
        mNumRows = o.mNumRows; mNumCols = o.mNumCols;
        allocate();
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            mData[i][j] = o.mData[i][j];
        return *this;
    }
    Matrix operator+(const Matrix& o) const {
        assert(mNumRows==o.mNumRows && mNumCols==o.mNumCols);
        Matrix r(mNumRows,mNumCols);
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            r.mData[i][j] = mData[i][j]+o.mData[i][j];
        return r;
    }
    Matrix operator-(const Matrix& o) const {
        assert(mNumRows==o.mNumRows && mNumCols==o.mNumCols);
        Matrix r(mNumRows,mNumCols);
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            r.mData[i][j] = mData[i][j]-o.mData[i][j];
        return r;
    }
    Matrix operator*(double s) const {
        Matrix r(mNumRows,mNumCols);
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            r.mData[i][j] = mData[i][j]*s;
        return r;
    }
    Matrix operator*(const Matrix& o) const {
        assert(mNumCols==o.mNumRows);
        Matrix r(mNumRows,o.mNumCols);
        for (int i=0;i<mNumRows;i++)
            for (int j=0;j<o.mNumCols;j++)
                for (int k=0;k<mNumCols;k++)
                    r.mData[i][j] += mData[i][k]*o.mData[k][j];
        return r;
    }
    Vector operator*(const Vector& v) const {
        assert(mNumCols==v.size());
        Vector r(mNumRows);
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            r(i+1) += mData[i][j]*v(j+1);
        return r;
    }
    Matrix operator-() const { return (*this)*(-1.0); }

    double& operator()(int i, int j) {          // 1-based
        assert(i>=1&&i<=mNumRows&&j>=1&&j<=mNumCols);
        return mData[i-1][j-1];
    }
    double operator()(int i, int j) const {
        assert(i>=1&&i<=mNumRows&&j>=1&&j<=mNumCols);
        return mData[i-1][j-1];
    }
    int numRows() const { return mNumRows; }
    int numCols() const { return mNumCols; }

    Matrix transpose() const {
        Matrix r(mNumCols,mNumRows);
        for (int i=0;i<mNumRows;i++) for (int j=0;j<mNumCols;j++)
            r.mData[j][i] = mData[i][j];
        return r;
    }

    double determinant() const {
        assert(mNumRows==mNumCols);
        int n = mNumRows;
        if (n==1) return mData[0][0];
        if (n==2) return mData[0][0]*mData[1][1]-mData[0][1]*mData[1][0];
        double det = 0;
        for (int col=0;col<n;col++) {
            Matrix sub(n-1,n-1);
            for (int i=1;i<n;i++) {
                int sc=0;
                for (int j=0;j<n;j++) {
                    if (j==col) continue;
                    sub.mData[i-1][sc++] = mData[i][j];
                }
            }
            det += ((col%2==0)?1:-1)*mData[0][col]*sub.determinant();
        }
        return det;
    }

    Matrix inverse() const {
        assert(mNumRows==mNumCols);
        int n = mNumRows;
        Matrix aug(n,2*n);
        for (int i=0;i<n;i++) {
            for (int j=0;j<n;j++) aug.mData[i][j] = mData[i][j];
            aug.mData[i][n+i] = 1.0;
        }
        for (int col=0;col<n;col++) {
            int piv=col;
            for (int r=col+1;r<n;r++)
                if (std::abs(aug.mData[r][col])>std::abs(aug.mData[piv][col])) piv=r;
            std::swap(aug.mData[col],aug.mData[piv]);
            double pv = aug.mData[col][col];
            assert(std::abs(pv)>1e-12);
            for (int j=0;j<2*n;j++) aug.mData[col][j] /= pv;
            for (int r=0;r<n;r++) {
                if (r==col) continue;
                double f = aug.mData[r][col];
                for (int j=0;j<2*n;j++) aug.mData[r][j] -= f*aug.mData[col][j];
            }
        }
        Matrix inv(n,n);
        for (int i=0;i<n;i++) for (int j=0;j<n;j++)
            inv.mData[i][j] = aug.mData[i][n+j];
        return inv;
    }

    Matrix pseudoInverse() const {
        if (mNumRows>=mNumCols) {
            Matrix At = transpose();
            return (At*(*this)).inverse()*At;
        } else {
            Matrix At = transpose();
            return At*((*this)*At).inverse();
        }
    }

    static Matrix identity(int n) {
        Matrix I(n,n);
        for (int i=0;i<n;i++) I.mData[i][i]=1.0;
        return I;
    }
    friend Matrix operator*(double s, const Matrix& m) { return m*s; }
    friend std::ostream& operator<<(std::ostream& os, const Matrix& m) {
        for (int i=0;i<m.mNumRows;i++) {
            os << "[ ";
            for (int j=0;j<m.mNumCols;j++) os << m.mData[i][j] << " ";
            os << "]\n";
        }
        return os;
    }
};


//  CLASS: LinearSystem  (Gaussian Elimination + pivoting)
class LinearSystem {
private:
    LinearSystem(const LinearSystem&) = delete;

protected:
    int     mSize;
    Matrix* mpA;
    Vector* mpb;

public:
    LinearSystem(const Matrix& A, const Vector& b) {
        assert(A.numRows()==A.numCols() && A.numRows()==b.size());
        mSize = A.numRows();
        mpA   = new Matrix(A);
        mpb   = new Vector(b);
    }
    virtual ~LinearSystem() { delete mpA; delete mpb; }

    virtual Vector Solve() {
        int n = mSize;
        Matrix A(*mpA); Vector b(*mpb);
        for (int col=0;col<n;col++) {
            int piv=col;
            for (int row=col+1;row<n;row++)
                if (std::abs(A(row+1,col+1))>std::abs(A(piv+1,col+1))) piv=row;
            for (int j=1;j<=n;j++) std::swap(A(col+1,j),A(piv+1,j));
            std::swap(b(col+1),b(piv+1));
            double pv = A(col+1,col+1);
            if (std::abs(pv)<1e-12) throw std::runtime_error("Matrix is singular");
            for (int row=col+1;row<n;row++) {
                double f = A(row+1,col+1)/pv;
                for (int j=col+1;j<=n;j++) A(row+1,j) -= f*A(col+1,j);
                b(row+1) -= f*b(col+1);
            }
        }
        Vector x(n);
        for (int i=n;i>=1;i--) {
            double sum=b(i);
            for (int j=i+1;j<=n;j++) sum -= A(i,j)*x(j);
            x(i) = sum/A(i,i);
        }
        return x;
    }
};


//  CLASS: PosSymLinSystem  (Conjugate Gradient Method)
class PosSymLinSystem : public LinearSystem {
public:
    PosSymLinSystem(const Matrix& A, const Vector& b) : LinearSystem(A,b) {
        for (int i=1;i<=mSize;i++)
            for (int j=i+1;j<=mSize;j++)
                if (std::abs((*mpA)(i,j)-(*mpA)(j,i))>1e-10)
                    throw std::runtime_error("Matrix is not symmetric");
    }
    ~PosSymLinSystem() override = default;

    Vector Solve() override {
        int n = mSize;
        Vector x(n);
        Vector r = *mpb - (*mpA)*x;
        Vector p = r;
        double rsOld = r*r;
        for (int it=0;it<10000;it++) {
            Vector Ap = (*mpA)*p;
            double alpha = rsOld/(p*Ap);
            x = x + alpha*p;
            r = r - alpha*Ap;
            double rsNew = r*r;
            if (std::sqrt(rsNew)<1e-10) break;
            p = r + (rsNew/rsOld)*p;
            rsOld = rsNew;
        }
        return x;
    }
};


//  CLASS: LinearRegression  (Part B — CPU Performance dataset)
struct CPUInstance { double MYCT,MMIN,MMAX,CACH,CHMIN,CHMAX,PRP; };

class LinearRegression {
public:
    static std::vector<CPUInstance> loadDataset(const std::string& path) {
        std::vector<CPUInstance> data;
        std::ifstream file(path);
        if (!file.is_open()) throw std::runtime_error("Cannot open: "+path);
        std::string line;
        while (std::getline(file,line)) {
            if (line.empty()) continue;
            std::stringstream ss(line); std::string tok;
            std::vector<std::string> toks;
            while (std::getline(ss,tok,',')) toks.push_back(tok);
            if (toks.size()<10) continue;
            CPUInstance inst;
            inst.MYCT=std::stod(toks[2]); inst.MMIN=std::stod(toks[3]);
            inst.MMAX=std::stod(toks[4]); inst.CACH=std::stod(toks[5]);
            inst.CHMIN=std::stod(toks[6]);inst.CHMAX=std::stod(toks[7]);
            inst.PRP=std::stod(toks[8]);
            data.push_back(inst);
        }
        return data;
    }

    static void trainTestSplit(const std::vector<CPUInstance>& data,
                               std::vector<CPUInstance>& train,
                               std::vector<CPUInstance>& test,
                               double ratio=0.8)
    {
        int nT=(int)(data.size()*ratio);
        train.assign(data.begin(),data.begin()+nT);
        test.assign(data.begin()+nT,data.end());
    }

    static void buildSystem(const std::vector<CPUInstance>& inst,
                            Matrix& A, Vector& b)
    {
        int n=(int)inst.size(); A=Matrix(n,6); b=Vector(n);
        for (int i=0;i<n;i++) {
            A(i+1,1)=inst[i].MYCT; A(i+1,2)=inst[i].MMIN;
            A(i+1,3)=inst[i].MMAX; A(i+1,4)=inst[i].CACH;
            A(i+1,5)=inst[i].CHMIN;A(i+1,6)=inst[i].CHMAX;
            b(i+1)=inst[i].PRP;
        }
    }

    static Vector solve(const Matrix& A, const Vector& b) {
        return A.pseudoInverse()*b;
    }

    static double evaluateRMSE(const std::vector<CPUInstance>& test,
                               const Vector& p)
    {
        double s=0;
        for (auto& inst:test) {
            double pred=p(1)*inst.MYCT+p(2)*inst.MMIN+p(3)*inst.MMAX
                       +p(4)*inst.CACH+p(5)*inst.CHMIN+p(6)*inst.CHMAX;
            double e=pred-inst.PRP; s+=e*e;
        }
        return std::sqrt(s/test.size());
    }

    static void printParams(const Vector& p) {
        const char* nm[]={"MYCT","MMIN","MMAX","CACH","CHMIN","CHMAX"};
        std::cout << "Model parameters:\n";
        for (int i=1;i<=6;i++)
            std::cout << "  x"<<i<<" ("<<nm[i-1]<<") = "<<p(i)<<"\n";
    }
};

// ═══════════════════════════════════════════════════════════════
//  MAIN
// ═══════════════════════════════════════════════════════════════

void sep(const char* t){std::cout<<"\n===== "<<t<<" =====\n";}

int main() {
    sep("Vector");
    Vector v1(3), v2(3);
    v1(1)=1;v1(2)=2;v1(3)=3; v2(1)=4;v2(2)=5;v2(3)=6;
    std::cout<<"v1+v2  = "<<(v1+v2)<<"\n";
    std::cout<<"v1*2   = "<<(v1*2.0)<<"\n";
    std::cout<<"v1.v2  = "<<(v1*v2)<<"\n";
    std::cout<<"||v1|| = "<<v1.norm()<<"\n";

    sep("Matrix");
    Matrix A(3,3);
    A(1,1)=2;A(1,2)=1;A(1,3)=1;
    A(2,1)=4;A(2,2)=3;A(2,3)=3;
    A(3,1)=8;A(3,2)=7;A(3,3)=9;
    std::cout<<"det(A) = "<<A.determinant()<<"\n";
    std::cout<<"A^{-1}:\n"<<A.inverse();
    std::cout<<"A*A^{-1} (~I):\n"<<(A*A.inverse());

    sep("Pseudo-inverse (3x2)");
    Matrix B(3,2);
    B(1,1)=1;B(1,2)=2; B(2,1)=3;B(2,2)=4; B(3,1)=5;B(3,2)=6;
    std::cout<<B.pseudoInverse();

    sep("LinearSystem — Gaussian Elimination");
    {
        Matrix Ag(2,2); Vector bg(2);
        Ag(1,1)=2;Ag(1,2)=1; Ag(2,1)=1;Ag(2,2)=3;
        bg(1)=5; bg(2)=10;
        LinearSystem sys(Ag,bg);
        std::cout<<"x = "<<sys.Solve()<<"  (expected [1, 3])\n";
    }

    sep("PosSymLinSystem — Conjugate Gradient");
    {
        Matrix Ac(2,2); Vector bc(2);
        Ac(1,1)=4;Ac(1,2)=1; Ac(2,1)=1;Ac(2,2)=3;
        bc(1)=1; bc(2)=2;
        PosSymLinSystem sys(Ac,bc);
        std::cout<<"CG x = "<<sys.Solve()<<"\n";
    }

    sep("Over-determined Least Squares");
    {
        Matrix Ao(3,2); Vector bo(3);
        Ao(1,1)=1;Ao(1,2)=1; Ao(2,1)=1;Ao(2,2)=2; Ao(3,1)=1;Ao(3,2)=3;
        bo(1)=1; bo(2)=2; bo(3)=2;
        std::cout<<"x = "<<LinearRegression::solve(Ao,bo)<<"\n";
    }

    sep("Linear Regression — CPU Performance");
    try {
        auto data = LinearRegression::loadDataset("machine.data");
        std::cout<<"Loaded "<<data.size()<<" instances\n";
        std::vector<CPUInstance> train,test;
        LinearRegression::trainTestSplit(data,train,test,0.8);
        Matrix Ar(1,1); Vector br(1);
        LinearRegression::buildSystem(train,Ar,br);
        Vector params = LinearRegression::solve(Ar,br);
        LinearRegression::printParams(params);
        std::cout<<"Train RMSE = "<<LinearRegression::evaluateRMSE(train,params)<<"\n";
        std::cout<<"Test  RMSE = "<<LinearRegression::evaluateRMSE(test,params)<<"\n";
    } catch(const std::exception& e) {
        std::cout<<"("<<e.what()<<")\n";
        std::cout<<"=> Download machine.data from UCI và executable.\n";
    }

    return 0;
}
