// Cymatics — resonating plate simulator
// Sand particles migrate to the nodal lines of a vibrating plate.
// Square plate: superposition of cos modes (free-edge approximation).
// Circular plate: Bessel modes J_n(k_nm r) * cos(n theta), zeros found numerically.
// C++17 / Qt6 Widgets, no other dependencies.

#include <QApplication>
#include <QWidget>
#include <QPainter>
#include <QTimer>
#include <QElapsedTimer>
#include <QHBoxLayout>
#include <QFormLayout>
#include <QComboBox>
#include <QSpinBox>
#include <QDoubleSpinBox>
#include <QSlider>
#include <QCheckBox>
#include <QPushButton>
#include <QLabel>
#include <QGroupBox>
#include <QStyleFactory>

#include <atomic>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <random>
#include <thread>
#include <vector>

// ----------------------------------------------------------------- utilities

static inline float clampf(float v, float lo, float hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

// J_n(x): std::cyl_bessel_j is C++17 (libstdc++, MSVC). Fallback via series+asymptotic not needed.
static inline double besselJ(int n, double x)
{
    return std::cyl_bessel_j(static_cast<double>(n), x);
}

// m-th positive zero of J_n, found by scan + bisection.
static double besselZero(int n, int m)
{
    double x = 0.5, prev = besselJ(n, x);
    int found = 0;
    for (double step = 0.02; x < 400.0; ) {
        double nx = x + step;
        double cur = besselJ(n, nx);
        if (prev == 0.0 || (prev < 0.0) != (cur < 0.0)) {
            double a = x, b = nx;
            for (int i = 0; i < 60; ++i) {
                double mid = 0.5 * (a + b);
                double fm = besselJ(n, mid);
                if ((fm < 0.0) == (besselJ(n, a) < 0.0)) a = mid; else b = mid;
            }
            if (++found == m)
                return 0.5 * (a + b);
        }
        prev = cur; x = nx;
    }
    return 3.8317; // unreachable for sane n,m
}

// ------------------------------------------------------------------ palettes

struct Palette {
    const char *name;
    QRgb (*map)(float t); // t in [0,1]
};

static QRgb palSand(float t)
{
    float r = clampf(0.35f + 0.75f * t, 0.f, 1.f);
    float g = clampf(0.30f + 0.68f * t, 0.f, 1.f);
    float b = clampf(0.22f + 0.55f * t, 0.f, 1.f);
    return qRgb(int(r * 255), int(g * 255), int(b * 255));
}
static QRgb palFire(float t)
{
    float r = clampf(t * 2.2f, 0.f, 1.f);
    float g = clampf(t * 1.4f - 0.25f, 0.f, 1.f);
    float b = clampf(t * 2.5f - 1.6f, 0.f, 1.f);
    return qRgb(int(r * 255), int(g * 255), int(b * 255));
}
static QRgb palIce(float t)
{
    float r = clampf(t * 1.8f - 0.7f, 0.f, 1.f);
    float g = clampf(t * 1.3f - 0.15f, 0.f, 1.f);
    float b = clampf(0.25f + t * 0.95f, 0.f, 1.f);
    return qRgb(int(r * 255), int(g * 255), int(b * 255));
}
static QRgb palEmerald(float t)
{
    float r = clampf(t * 1.6f - 0.75f, 0.f, 1.f);
    float g = clampf(t * 1.25f, 0.f, 1.f);
    float b = clampf(0.15f + t * 0.75f, 0.f, 1.f);
    return qRgb(int(r * 255), int(g * 255), int(b * 255));
}

static const Palette kPalettes[] = {
    { "Sand",    palSand },
    { "Fire",    palFire },
    { "Ice",     palIce },
    { "Emerald", palEmerald },
};

// ----------------------------------------------------------------- simulation

enum class PlateShape { Square, Circle };

struct SimParams {
    PlateShape shape   = PlateShape::Square;
    int   n            = 5;
    int   m            = 2;
    float mix          = 1.0f;   // [-1..1] weight of the swapped mode (square plate)
    int   particles    = 300000;
    float vibration    = 3.2f;   // random-kick amplitude, px
    float drift        = 55.0f;  // gradient descent force
    float trailDecay   = 0.86f;  // accumulation fade per frame
    float exposure     = 0.045f; // tone-map exposure
    int   palette      = 0;
    bool  showAmplitude = false;
    bool  animateMix    = false;
    bool  paused        = false;
};

class ChladniCanvas : public QWidget
{
    Q_OBJECT
public:
    static constexpr int N = 840; // simulation canvas, px (square)

    explicit ChladniCanvas(QWidget *parent = nullptr)
        : QWidget(parent), m_image(N, N, QImage::Format_RGB32)
    {
        setMinimumSize(560, 560);
        m_accum.assign(size_t(N) * N, 0.f);
        m_amp.assign(size_t(N) * N, 0.f);
        rebuildMode();
        resetParticles();

        connect(&m_timer, &QTimer::timeout, this, &ChladniCanvas::step);
        m_timer.start(16);
        m_clock.start();
    }

    SimParams params; // edited directly by the panel

    void rebuildMode()
    {
        // Precompute normalized standing-wave amplitude s(x,y) on the grid.
        if (params.shape == PlateShape::Circle) {
            m_besselK1 = besselZero(params.n, params.m);
            m_besselK2 = besselZero(params.m, std::max(1, params.n));
        }
        const int T = threadCount();
        std::vector<std::thread> th;
        std::atomic<float> maxAbs{0.f};
        for (int t = 0; t < T; ++t) {
            th.emplace_back([this, t, T, &maxAbs] {
                float localMax = 0.f;
                for (int y = t; y < N; y += T) {
                    float *row = &m_amp[size_t(y) * N];
                    for (int x = 0; x < N; ++x) {
                        float s = modeValue((x + 0.5f) / N, (y + 0.5f) / N);
                        row[x] = s;
                        localMax = std::max(localMax, std::fabs(s));
                    }
                }
                float cur = maxAbs.load(std::memory_order_relaxed);
                while (localMax > cur &&
                       !maxAbs.compare_exchange_weak(cur, localMax, std::memory_order_relaxed)) {}
            });
        }
        for (auto &x : th) x.join();

        const float inv = maxAbs.load() > 1e-9f ? 1.f / maxAbs.load() : 1.f;
        for (auto &v : m_amp) v *= inv;
    }

    void resetParticles()
    {
        m_px.resize(params.particles);
        m_py.resize(params.particles);
        std::mt19937 rng(0xC0FFEE);
        std::uniform_real_distribution<float> uni(0.f, 1.f);
        for (int i = 0; i < params.particles; ++i) {
            float x, y;
            do {
                x = uni(rng); y = uni(rng);
            } while (!inside(x, y));
            m_px[i] = x; m_py[i] = y;
        }
        std::fill(m_accum.begin(), m_accum.end(), 0.f);
    }

    float fps() const { return m_fps; }

signals:
    void statsChanged();

private slots:
    void step()
    {
        if (!params.paused) {
            if (params.animateMix) {
                params.mix = std::sin(m_clock.elapsed() * 0.00035) ;
                rebuildModeThrottled();
            }
            advanceParticles();
            deposit();
        }
        composeImage();
        update();
        if (const char *df = getenv("DUMP_FRAMES")) {
            static int left = atoi(df);
            if (--left <= 0) { m_image.save("dump.png"); QApplication::quit(); }
        }

        ++m_frames;
        if (m_fpsClock.hasExpired(500) || !m_fpsClock.isValid()) {
            if (m_fpsClock.isValid())
                m_fps = m_frames * 1000.f / m_fpsClock.elapsed();
            m_frames = 0;
            m_fpsClock.restart();
            emit statsChanged();
        }
    }

protected:
    void paintEvent(QPaintEvent *) override
    {
        QPainter p(this);
        p.fillRect(rect(), QColor(8, 8, 12));
        const int side = std::min(width(), height());
        QRect target((width() - side) / 2, (height() - side) / 2, side, side);
        p.setRenderHint(QPainter::SmoothPixmapTransform);
        p.drawImage(target, m_image);
    }

private:
    static int threadCount()
    {
        return std::max(2u, std::thread::hardware_concurrency());
    }

    bool inside(float x, float y) const
    {
        if (params.shape == PlateShape::Circle) {
            float dx = x - 0.5f, dy = y - 0.5f;
            return dx * dx + dy * dy <= 0.2401f; // r = 0.49
        }
        return x > 0.002f && x < 0.998f && y > 0.002f && y < 0.998f;
    }

    // Standing-wave amplitude at normalized coords (u,v in [0,1]).
    float modeValue(float u, float v) const
    {
        if (params.shape == PlateShape::Circle) {
            float dx = u - 0.5f, dy = v - 0.5f;
            float r = std::sqrt(dx * dx + dy * dy) / 0.49f;
            if (r > 1.f) return 0.f;
            float th = std::atan2(dy, dx);
            float a = float(besselJ(params.n, m_besselK1 * r)) * std::cos(params.n * th);
            float b = float(besselJ(params.m, m_besselK2 * r)) * std::cos(params.m * th);
            return a + params.mix * b;
        }
        const float pi = 3.14159265358979f;
        return std::cos(params.n * pi * u) * std::cos(params.m * pi * v)
             + params.mix * std::cos(params.m * pi * u) * std::cos(params.n * pi * v);
    }

    float sampleAmp(float u, float v) const
    {
        int x = int(clampf(u, 0.f, 0.9999f) * N);
        int y = int(clampf(v, 0.f, 0.9999f) * N);
        return m_amp[size_t(y) * N + x];
    }

    void rebuildModeThrottled()
    {
        if (m_modeClock.isValid() && !m_modeClock.hasExpired(60))
            return;
        rebuildMode();
        m_modeClock.restart();
    }

    void advanceParticles()
    {
        const int T = threadCount();
        const int count = int(m_px.size());
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) {
            th.emplace_back([this, t, T, count] {
                std::mt19937 rng(0x9E3779B9u * (t + 1) + m_seedTick);
                std::normal_distribution<float> gauss(0.f, 1.f);
                std::uniform_real_distribution<float> uni(0.f, 1.f);
                const float px2u = 1.f / N;
                const float jitter = params.vibration * px2u;
                const float force  = params.drift * px2u * px2u;
                const float eps    = 1.5f * px2u;

                for (int i = t; i < count; i += T) {
                    float x = m_px[i], y = m_py[i];
                    float s = sampleAmp(x, y);
                    float a = std::fabs(s);

                    // random kick, stronger where the plate shakes harder
                    x += gauss(rng) * jitter * a;
                    y += gauss(rng) * jitter * a;

                    // drift down the gradient of s^2 (toward nodal lines)
                    float sx1 = sampleAmp(x + eps, y), sx0 = sampleAmp(x - eps, y);
                    float sy1 = sampleAmp(x, y + eps), sy0 = sampleAmp(x, y - eps);
                    x -= force * (sx1 * sx1 - sx0 * sx0) / (2.f * eps);
                    y -= force * (sy1 * sy1 - sy0 * sy0) / (2.f * eps);

                    if (!inside(x, y)) {
                        // fell off the plate: pour new sand at a random spot
                        do { x = uni(rng); y = uni(rng); } while (!inside(x, y));
                    }
                    m_px[i] = x; m_py[i] = y;
                }
            });
        }
        for (auto &x : th) x.join();
        ++m_seedTick;
    }

    void deposit()
    {
        // fade
        const float d = params.trailDecay;
        const int T = threadCount();
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) {
            th.emplace_back([this, t, T, d] {
                const size_t total = m_accum.size();
                const size_t chunk = (total + T - 1) / T;
                const size_t b = t * chunk, e = std::min(total, b + chunk);
                for (size_t i = b; i < e; ++i) m_accum[i] *= d;
            });
        }
        for (auto &x : th) x.join();

        // single-threaded deposit: ~particle-count additions, negligible
        const int count = int(m_px.size());
        for (int i = 0; i < count; ++i) {
            int x = int(m_px[i] * N), y = int(m_py[i] * N);
            if (uint(x) < uint(N) && uint(y) < uint(N))
                m_accum[size_t(y) * N + x] += 1.f;
        }
    }

    void composeImage()
    {
        const int palIdx = params.palette;
        const bool bg = params.showAmplitude;
        const float expo = params.exposure;
        const int T = threadCount();
        std::vector<std::thread> th;
        for (int t = 0; t < T; ++t) {
            th.emplace_back([this, t, T, palIdx, bg, expo] {
                for (int y = t; y < N; y += T) {
                    QRgb *out = reinterpret_cast<QRgb *>(m_image.scanLine(y));
                    const float *acc = &m_accum[size_t(y) * N];
                    const float *amp = &m_amp[size_t(y) * N];
                    for (int x = 0; x < N; ++x) {
                        float v = 1.f - std::exp(-acc[x] * expo);
                        QRgb c = kPalettes[palIdx].map(clampf(v, 0.f, 1.f));
                        if (bg) {
                            int base = int(std::fabs(amp[x]) * 46.f);
                            c = qRgb(std::min(255, qRed(c)   + base / 3),
                                     std::min(255, qGreen(c) + base / 3),
                                     std::min(255, qBlue(c)  + base));
                        }
                        out[x] = c;
                    }
                }
            });
        }
        for (auto &x : th) x.join();
    }

    QImage m_image;
    std::vector<float> m_accum, m_amp;
    std::vector<float> m_px, m_py;
    double m_besselK1 = 3.83, m_besselK2 = 3.83;

    QTimer m_timer;
    QElapsedTimer m_clock, m_fpsClock, m_modeClock;
    uint32_t m_seedTick = 1;
    int m_frames = 0;
    float m_fps = 0.f;
};

// -------------------------------------------------------------------- window

class MainWindow : public QWidget
{
    Q_OBJECT
public:
    MainWindow()
    {
        setWindowTitle("Cymatics — vibrating plate");
        auto *canvas = new ChladniCanvas;

        auto *shape = new QComboBox;
        shape->addItems({ "Square plate", "Circular plate" });

        auto *spinN = new QSpinBox;  spinN->setRange(0, 16); spinN->setValue(canvas->params.n);
        auto *spinM = new QSpinBox;  spinM->setRange(0, 16); spinM->setValue(canvas->params.m);

        auto *mix = new QSlider(Qt::Horizontal);
        mix->setRange(-100, 100);
        mix->setValue(int(canvas->params.mix * 100));
        auto *mixLabel = new QLabel(QString::number(canvas->params.mix, 'f', 2));

        auto *particles = new QSpinBox;
        particles->setRange(10000, 1500000);
        particles->setSingleStep(50000);
        particles->setValue(canvas->params.particles);

        auto *vib = new QDoubleSpinBox;  vib->setRange(0.0, 20.0); vib->setSingleStep(0.2);
        vib->setValue(canvas->params.vibration);
        auto *drift = new QDoubleSpinBox; drift->setRange(0.0, 400.0); drift->setSingleStep(5.0);
        drift->setValue(canvas->params.drift);

        auto *decay = new QDoubleSpinBox; decay->setRange(0.50, 0.999); decay->setDecimals(3);
        decay->setSingleStep(0.01); decay->setValue(canvas->params.trailDecay);
        auto *expo = new QDoubleSpinBox; expo->setRange(0.005, 0.5); expo->setDecimals(3);
        expo->setSingleStep(0.005); expo->setValue(canvas->params.exposure);

        auto *palette = new QComboBox;
        for (const auto &p : kPalettes) palette->addItem(p.name);

        auto *showAmp = new QCheckBox("Show mode amplitude");
        auto *animMix = new QCheckBox("Animate mode mix");

        auto *randomize = new QPushButton("Randomize mode");
        auto *reset     = new QPushButton("Reset sand");
        auto *pause     = new QPushButton("Pause");
        pause->setCheckable(true);

        auto *stats = new QLabel;
        stats->setStyleSheet("color:#8fa;font-family:monospace");

        auto *form = new QFormLayout;
        form->addRow("Plate", shape);
        form->addRow("Mode n", spinN);
        form->addRow("Mode m", spinM);
        auto *mixRow = new QHBoxLayout;
        mixRow->addWidget(mix); mixRow->addWidget(mixLabel);
        form->addRow("Mix", mixRow);
        form->addRow("Particles", particles);
        form->addRow("Vibration", vib);
        form->addRow("Drift force", drift);
        form->addRow("Trail decay", decay);
        form->addRow("Exposure", expo);
        form->addRow("Palette", palette);
        form->addRow(showAmp);
        form->addRow(animMix);
        form->addRow(randomize);
        form->addRow(reset);
        form->addRow(pause);
        form->addRow(stats);

        auto *group = new QGroupBox("Parameters");
        group->setLayout(form);
        group->setFixedWidth(280);

        auto *layout = new QHBoxLayout(this);
        layout->addWidget(group);
        layout->addWidget(canvas, 1);

        auto rebuild = [canvas] { canvas->rebuildMode(); };

        connect(shape, &QComboBox::currentIndexChanged, this, [canvas, rebuild](int i) {
            canvas->params.shape = i ? PlateShape::Circle : PlateShape::Square;
            rebuild();
            canvas->resetParticles();
        });
        connect(spinN, &QSpinBox::valueChanged, this, [canvas, rebuild](int v) {
            canvas->params.n = v; rebuild();
        });
        connect(spinM, &QSpinBox::valueChanged, this, [canvas, rebuild](int v) {
            canvas->params.m = v; rebuild();
        });
        connect(mix, &QSlider::valueChanged, this, [canvas, rebuild, mixLabel](int v) {
            canvas->params.mix = v / 100.f;
            mixLabel->setText(QString::number(canvas->params.mix, 'f', 2));
            rebuild();
        });
        connect(particles, &QSpinBox::valueChanged, this, [canvas](int v) {
            canvas->params.particles = v; canvas->resetParticles();
        });
        connect(vib,   &QDoubleSpinBox::valueChanged, this, [canvas](double v) { canvas->params.vibration = float(v); });
        connect(drift, &QDoubleSpinBox::valueChanged, this, [canvas](double v) { canvas->params.drift = float(v); });
        connect(decay, &QDoubleSpinBox::valueChanged, this, [canvas](double v) { canvas->params.trailDecay = float(v); });
        connect(expo,  &QDoubleSpinBox::valueChanged, this, [canvas](double v) { canvas->params.exposure = float(v); });
        connect(palette, &QComboBox::currentIndexChanged, this, [canvas](int i) { canvas->params.palette = i; });
        connect(showAmp, &QCheckBox::toggled, this, [canvas](bool b) { canvas->params.showAmplitude = b; });
        connect(animMix, &QCheckBox::toggled, this, [canvas](bool b) { canvas->params.animateMix = b; });
        connect(pause, &QPushButton::toggled, this, [canvas, pause](bool b) {
            canvas->params.paused = b;
            pause->setText(b ? "Resume" : "Pause");
        });
        connect(reset, &QPushButton::clicked, this, [canvas] { canvas->resetParticles(); });
        connect(randomize, &QPushButton::clicked, this, [spinN, spinM, mix] {
            static std::mt19937 rng{std::random_device{}()};
            std::uniform_int_distribution<int> di(1, 9);
            std::uniform_int_distribution<int> dm(-100, 100);
            int a = di(rng), b = di(rng);
            if (a == b) b = (b % 9) + 1;
            spinN->setValue(a);
            spinM->setValue(b);
            mix->setValue(dm(rng));
        });
        connect(canvas, &ChladniCanvas::statsChanged, this, [canvas, stats] {
            stats->setText(QString("fps %1   %2 particles")
                           .arg(canvas->fps(), 0, 'f', 1)
                           .arg(canvas->params.particles));
        });

        resize(1180, 900);
    }
};

int main(int argc, char **argv)
{
    QApplication app(argc, argv);
    app.setStyle(QStyleFactory::create("Fusion"));
    QPalette pal;
    pal.setColor(QPalette::Window, QColor(37, 37, 42));
    pal.setColor(QPalette::WindowText, QColor(220, 220, 224));
    pal.setColor(QPalette::Base, QColor(28, 28, 32));
    pal.setColor(QPalette::Text, QColor(220, 220, 224));
    pal.setColor(QPalette::Button, QColor(48, 48, 54));
    pal.setColor(QPalette::ButtonText, QColor(220, 220, 224));
    pal.setColor(QPalette::Highlight, QColor(70, 120, 200));
    app.setPalette(pal);

    MainWindow w;
    w.show();
    return app.exec();
}

#include "main.moc"
