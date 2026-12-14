#include <iostream>
#include <fstream>
#include <vector>
#include <complex>
#include <cmath>
#include <QApplication>
#include <QHBoxLayout>
#include <QWidget>
#include <QtDataVisualization/Q3DScatter>
#include <QtDataVisualization/QScatter3DSeries>
#include <QtDataVisualization/QScatterDataProxy>
#include <QtDataVisualization/QValue3DAxis>
#include <QColor>
#include <QVector3D>
#include <algorithm>
#include <QtDataVisualization/Q3DTheme>
#include <random>
#include <QSlider>
#include <QLabel>
#include <QVBoxLayout>
#include <QPushButton>

using namespace std;

double assocLegendre(int l, int m, double x) {
    double pmm = 1.0;
    if (m > 0) {
        double somx2 = sqrt((1.0 - x) * (1.0 + x));
        double fact = 1.0;
        for (int i = 1; i <= m; i++) {
            pmm *= -fact * somx2;
            fact += 2.0;
        }
    }
    if (l == m) return pmm;
    double pmmp1 = x * (2 * m + 1) * pmm;
    if (l == m + 1) return pmmp1;
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ll++) {
        pll = ((2 * ll - 1) * x * pmmp1 - (ll + m - 1) * pmm) / (ll - m);
        pmm = pmmp1;
        pmmp1 = pll;
    }
    return pll;
}

complex<double> sphericalHarmonic(int l, int m, double theta, double phi) {
    int am = abs(m);
    double x = cos(theta);
    double Plm = assocLegendre(l, am, x);
    double norm = sqrt((2.0 * l + 1.0) / (4.0 * M_PI) *
    tgamma(l - am + 1.0) / tgamma(l + am + 1.0));
    complex<double> Y = norm * Plm * polar(1.0, am * phi);
    if (m < 0) Y = pow(-1.0, am) * conj(Y);
    return Y;
}

double radialF(double V, double r, double E, int l) {
    return 2.0 * (V - E) + l * (l + 1) / (r * r);
}

inline double numerovStep(double um, double u0, double Fm, double F0, double Fp, double h){
    return (2.0*u0*(1 + 5.0/12.0*h*h*F0) - um*(1.0 - h*h/12.0*Fm))/(1.0 - h*h/12.0*Fp); 
}

int  numerovInt(const vector<double>& V, int l, double E, double h, double rmin, vector<double>& u, int iend) {
    int nodes = 0;
    u[0] = pow(rmin, l+1);
    u[1] = pow(rmin +h, l+1);
  
    for (int i = 1; i < iend; i++) {
        double r = rmin + i*h;
        u[i+1] = numerovStep(u[i-1], u[i], radialF(V[i-1], r-h, E, l), radialF(V[i], r, E, l), radialF(V[i+1], r+h, E, l), h);
        if (u[i + 1] * u[i] < 0) nodes++;
    }
    return nodes;
  }

double solveRadial(const vector<double>& V, int l, int nodes, double h, double rmin,
                   double Elo, double Ehi, vector<double>& u) {
    int N = V.size();
    vector<double> tmp(N);
    for (int it = 0; it < 100; it++) {
        double E = 0.5 * (Elo + Ehi);
        if (numerovInt(V, l, E, h, rmin, tmp, N - 1) > nodes) Ehi = E; else Elo = E;
    }
    double E = 0.5 * (Elo + Ehi);

    int ic = N - 2;
    while (ic > 2 && radialF(V[ic], rmin + ic * h, E, l) > 0) ic--;

    numerovInt(V, l, E, h, rmin, u, ic);
    vector<double> in(N);
    in[N - 1] = 1e-10;
    in[N - 2] = in[N - 1] * exp(sqrt(-2.0 * E) * h);
    for (int i = N - 2; i >= 1; i--) {
        double r = rmin + i * h;
        in[i - 1] = numerovStep(in[i + 1], in[i],
                                radialF(V[i + 1], r + h, E, l), radialF(V[i], r, E, l),
                                radialF(V[i - 1], r - h, E, l), h);
    }
    double s = u[ic] / in[ic];
    for (int i = ic + 1; i < N; i++) u[i] = in[i] * s;

    double nrm = 0.0;
    for (int i = 0; i < N; i++) nrm += u[i] * u[i] * h;
    nrm = sqrt(nrm);
    for (double& x : u) x /= nrm;
    return E;
}

vector<double> hartree(const vector<double>& u, double h, double rmin) {
    int N = u.size();
    vector<double> VH(N), inner(N), outer(N);
    double s = 0.0;
    for (int i = 0; i < N; i++) { s += u[i] * u[i] * h; inner[i] = s; }
    s = 0.0;
    for (int i = N - 1; i >= 0; i--) { outer[i] = s; s += u[i] * u[i] / (rmin + i * h) * h; }
    for (int i = 0; i < N; i++) VH[i] = inner[i] / (rmin + i * h) + outer[i];
    return VH;
}

QColor colormap(double t) {
    static const double stops[5][3] = {
        {0, 0, 4}, {87, 16, 110}, {188, 55, 84}, {249, 142, 9}, {252, 255, 164}
    };
    t = clamp(t, 0.0, 1.0) * 4.0;
    int i = min(int(t), 3);
    double f = t - i;
    return QColor(int(stops[i][0] + f * (stops[i+1][0] - stops[i][0])),
                  int(stops[i][1] + f * (stops[i+1][1] - stops[i][1])),
                  int(stops[i][2] + f * (stops[i+1][2] - stops[i][2])));
}


int main(int argc, char *argv[]) {
    int n = 1;
    int l = 0;
    int m = 0;
    double Z = 2.0;

    cout << "Specify quantum numbers" << endl;
    cout << "Principal quantum number (n):" << endl;
    cin >> n;
    cout << "Angular momentum quantum number (l):" << endl;
    cin >> l;
    cout << "Magnetic quantum number (m):" << endl;
    cin >> m;
    
    if (n <0 || l<0 || m<0){
        cerr << "Incorrect quantum number (required: n>0, l>0, m>0)\n";
        return 1;
    }
    else if (l >= n || abs(m) > l) {
        cerr << "Incorrect quantum numbers (required: l<n, |m|<=l)\n";
        return 1;
    }


    double rmin = 1e-4;
    double rmax = 10.0 * n * n;
    double h    = 0.01;
    int    Nr   = int((rmax - rmin) / h) + 1;

    vector<double> V(Nr), VH(Nr, 0.0), psi(Nr);
    double E = 0.0, Eold = 1.0, J = 0.0, Etot = 0.0;
    const double alpha = 0.85;
    double Elo = -0.5 * Z * Z / (n * n) - 0.05;
    bool converged = false;

    for (int it = 0; it < 300; it++) {
        for (int i = 0; i < Nr; i++) V[i] = -Z / (rmin + i * h) + VH[i];
        E = solveRadial(V, l, n - l - 1, h, rmin, Elo, -1e-6, psi);
        vector<double> VHnew = hartree(psi, h, rmin);
        J = 0.0;
        for (int i = 0; i < Nr; i++) J += psi[i] * psi[i] * VHnew[i] * h;
        Etot = 2.0 * E - J;

        for (int i = 0; i < Nr; i++) VH[i] = alpha * VHnew[i] + (1.0 - alpha) * VH[i];
        if (fabs(E - Eold) < 1e-10) { converged = true; cout << "SCF converged in " << it + 1 << " iterations\n"; break; }
        Eold = E;
    }
    if (!converged) cout << "SCF did not converge\n";

    vector<double> R(Nr), cdf(Nr);
    double acc = 0.0, radInt = 0.0, Pcum = 0.0;
    for (int i = 0; i < Nr; i++) {
        double r = rmin + i * h;
        R[i] = psi[i] / r;
        acc += psi[i] * psi[i];
        cdf[i] = acc;
        radInt += psi[i] * psi[i] * h;
        if (r <= 1.0) Pcum += psi[i] * psi[i] * h;
    }
    for (double &c : cdf) c /= acc;

    double fmax = 0.0;
    for (int k = 0; k < 2000; k++) {
        double th = (k + 0.5) * M_PI / 2000;
        fmax = max(fmax, norm(sphericalHarmonic(l, m, th, 0.0)) * sin(th));
    }

    double angInt = 0.0;
    const int Nth = 2000;
    double dth = M_PI / Nth;
    for (int k = 0; k < Nth; k++) {
        double th = (k + 0.5) * dth;
        angInt += norm(sphericalHarmonic(l, m, th, 0.0)) * sin(th) * dth * 2.0 * M_PI;
    }
    double totalProb = radInt * angInt;

    cout.setf(ios::fixed);
    cout.precision(6);
    cout << "=== Helium-like atom, restricted Hartree-Fock, both electrons in n=" << n
         << " l=" << l << " m=" << m << " (Z=" << Z << ") ===\n";
    cout << "Orbital energy eps = " << E << " Hartree\n";
    cout << "Coulomb integral J = " << J << " Hartree\n";
    cout << "Total energy       = " << Etot << " Hartree\n";
    cout << "Normalization check (should be 1.0): " << totalProb << "\n";
    cout << "Probability of finding an electron in r < a0: " << Pcum << "\n\n";
    double rmean = 0.0;
    for (int i = 0; i < Nr; i++) rmean += psi[i] * psi[i] * (rmin + i * h) * h;
    cout << "<r> = " << rmean << "\n";

    mt19937 rng(42);
    uniform_real_distribution<double> U(0.0, 1.0);
    
    struct Pt { float x, y, z, prob; };
    vector<Pt> pts;
    int N = 1e5;
    
    double maxProb = 0.0;
    ofstream fout("HeProbability.csv");
    fout << "x,y,z,prob,energy" << "\n";
    pts.reserve(N);
    while((int)pts.size()< N){
        double q = U(rng);
        int i = lower_bound(cdf.begin(), cdf.end(), q) - cdf.begin();
        if (i==0) i=1;
        double f = (q- cdf[i-1])/(cdf[i] - cdf[i-1]);
        double r = rmin + (i - 1 + f)*h;

        double theta;
        do { theta = U(rng) * M_PI; }
        while (U(rng) * fmax > norm(sphericalHarmonic(l, m, theta, 0.0)) * sin(theta));
        double phi = U(rng) * 2.0 * M_PI;

        double Prob = R[i] * R[i] * norm(sphericalHarmonic(l, m, theta, phi));
        double x = r * sin(theta) * cos(phi);
        double y = r * sin(theta) * sin(phi);
        double z = r * cos(theta); 

        pts.push_back({(float)x, (float)y, (float)z, (float)Prob});
        maxProb = max(maxProb, Prob);

        fout << x << "," << y << "," << z << "," << Prob << "," << E << "\n";
    }

    fout.close();
    cout << "Saved to HeProbability.csv\n";

    int vecsiz = pts.size();
    cout << vecsiz << endl;

    char plotmaybe;

    cout << "Would you like to open Qt plot? y/n?" << endl;
    cin >> plotmaybe;

    if(plotmaybe == 'y'){
        QApplication app(argc, argv);

        const int nBins = 24;     

        vector<float> pv;
        pv.reserve(pts.size());
        for (const Pt &p : pts) pv.push_back(p.prob);
        size_t k = size_t(pv.size() * 0.99);
        nth_element(pv.begin(), pv.begin() + k, pv.end());
        double pRef = pv[k];
        pv.clear();
        pv.shrink_to_fit();

        const double gamma = 0.4;

        vector<vector<QVector3D>> binPts(nBins);
        float extent = 0.0f;
        for (const Pt &p : pts) {
            double t = pow(min(p.prob / pRef, 1.0), gamma);
            int b = min(int(t * nBins), nBins - 1);
            binPts[b].push_back(QVector3D(p.x, p.z, p.y));
            extent = max({extent, fabs(p.x), fabs(p.y), fabs(p.z)});
        }

        pts.clear();
        pts.shrink_to_fit();
        extent *= 1.05f;



        auto *graph = new Q3DScatter();
        graph->setShadowQuality(QAbstract3DGraph::ShadowQualityNone);
        graph->setAspectRatio(1.0);
        graph->setHorizontalAspectRatio(1.0);

        graph->axisX()->setRange(-extent, extent);
        graph->axisY()->setRange(-extent, extent);
        graph->axisZ()->setRange(-extent, extent);
        
        graph->axisX()->setTitle("X");
        graph->axisY()->setTitle("Z");
        graph->axisZ()->setTitle("Y");

        auto *theme = graph->activeTheme();
        theme->setType(Q3DTheme::ThemeQt);   
        theme->setWindowColor(Qt::white);
        theme->setBackgroundColor(Qt::white);
        theme->setBackgroundEnabled(false);    
        theme->setGridEnabled(false);            

        theme->setLabelBackgroundEnabled(false);
        theme->setLabelBorderEnabled(false);
        theme->setLabelTextColor(Qt::white);

        graph->axisX()->setTitleVisible(false);
        graph->axisY()->setTitleVisible(false);
        graph->axisZ()->setTitleVisible(false);

        vector<QScatter3DSeries*> seriesOf(nBins, nullptr);
        for (int b = 0; b < nBins; b++) {
            if (binPts[b].empty()) continue;
            auto *series = new QScatter3DSeries;
            series->setMesh(QAbstract3DSeries::MeshSphere);
            series->setItemSize(0.02f);
            series->setColorStyle(Q3DTheme::ColorStyleUniform);
            series->setBaseColor(colormap(0.15 + 0.85 * (b + 0.5) / nBins));
            graph->addSeries(series);
            seriesOf[b] = series;
        }

        auto applyCut = [&](float cut) {
            for (int b = 0; b < nBins; b++) {
                if (!seriesOf[b]) continue;
                auto *arr = new QScatterDataArray;
                arr->reserve(int(binPts[b].size()));
                for (const QVector3D &v : binPts[b])
                    if (v.z() >= cut) arr->append(QScatterDataItem(v));
                seriesOf[b]->dataProxy()->resetArray(arr); 
            }
        };

        applyCut(-extent);
      

        const int steps = 200;
        auto *slider = new QSlider(Qt::Horizontal);
        slider->setRange(0, steps);
        slider->setValue(0);
        auto *label = new QLabel("Slicer: Y = 0");

        QObject::connect(slider, &QSlider::valueChanged, [&](int v) {
            float cut = -extent + 2.0f * extent * v / steps;
            label->setText(QString("Slicer: Y <= %1").arg(cut, 0, 'f', 2));
            applyCut(cut);
        });

        QWidget *container = QWidget::createWindowContainer(graph);
        QWidget window;
        window.resize(1600, 1200);
        auto *layout = new QHBoxLayout(&window);
        layout->addWidget(container, 1);
        layout->addWidget(label);
        layout->addWidget(slider);

        auto *ssBtn = new QPushButton("Zapisz zrzut ekranu");
        QObject::connect(ssBtn, &QPushButton::clicked, [&](){
          QImage img = graph->renderToImage(4, QSize(1500, 1100));
          QString filename = QString("He_n%1_l%2_m%3.png").arg(n).arg(l).arg(m);
          if (img.save(filename)) {
            cout << "Zapisano wykres do " << filename.toStdString() << endl;
          }
        });

        layout->addWidget(ssBtn);
        window.show();

         return app.exec();
    }
    else {
        return 0;
    }
}
