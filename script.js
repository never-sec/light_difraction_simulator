// --- МАТЕМАТИКА И ФИЗИКА (Фраунгофер) ---
function sinc(x) {
    if (Math.abs(x) < 1e-6) return 1;
    return Math.sin(x) / x;
}

function besselJ1(x) {
    let ax = Math.abs(x);
    let y, ans1, ans2;
    if (ax < 8.0) {
        y = x * x;
        ans1 = x * (72362614232.0 + y * (-7895059235.0 + y * (242396853.1 +
            y * (-2972611.439 + y * (15704.48260 + y * (-30.16036606))))));
        ans2 = 144725228442.0 + y * (2300535178.0 + y * (18583304.74 +
            y * (99447.43394 + y * (376.9991397 + y * 1.0))));
        return ans1 / ans2;
    } else {
        let z = 8.0 / ax;
        y = z * z;
        let xx = ax - 2.356194491;
        ans1 = 1.0 + y * (0.183105e-2 + y * (-0.3516396496e-4 +
            y * (0.2457520174e-5 + y * (-0.240337019e-6))));
        ans2 = 0.04687499995 + y * (-0.2002690873e-3 +
            y * (0.8449199096e-5 + y * (-0.88228987e-6 + y * 0.105787412e-6)));
        let res = Math.sqrt(0.636619772 / ax) * (Math.cos(xx) * ans1 - z * Math.sin(xx) * ans2);
        return x < 0 ? -res : res;
    }
}

function waveLengthToRGB(Wavelength) {
    let R, G, B, alpha;
    if (Wavelength >= 380 && Wavelength < 440) {
        R = -(Wavelength - 440) / (440 - 380); G = 0.0; B = 1.0;
    } else if (Wavelength >= 440 && Wavelength < 490) {
        R = 0.0; G = (Wavelength - 440) / (490 - 440); B = 1.0;
    } else if (Wavelength >= 490 && Wavelength < 510) {
        R = 0.0; G = 1.0; B = -(Wavelength - 510) / (510 - 490);
    } else if (Wavelength >= 510 && Wavelength < 580) {
        R = (Wavelength - 510) / (580 - 510); G = 1.0; B = 0.0;
    } else if (Wavelength >= 580 && Wavelength < 645) {
        R = 1.0; G = -(Wavelength - 645) / (645 - 580); B = 0.0;
    } else if (Wavelength >= 645 && Wavelength <= 780) {
        R = 1.0; G = 0.0; B = 0.0;
    } else { R = 0.0; G = 0.0; B = 0.0; }

    if (Wavelength >= 380 && Wavelength < 420) alpha = 0.3 + 0.7 * (Wavelength - 380) / (420 - 380);
    else if (Wavelength >= 420 && Wavelength < 700) alpha = 1.0;
    else if (Wavelength >= 700 && Wavelength <= 780) alpha = 0.3 + 0.7 * (780 - Wavelength) / (780 - 700);
    else alpha = 0.0;

    R = Math.round(R * alpha * 255);
    G = Math.round(G * alpha * 255);
    B = Math.round(B * alpha * 255);
    return { r: R, g: G, b: B };
}

// --- ГЛОБАЛЬНЫЕ ПЕРЕМЕННЫЕ ---
const I0 = 1.0; 
const SCREEN_WIDTH = 0.04; 
const POINTS_1D = 2000; 

let chart; 
const canvas2d = document.getElementById('canvas2d');
const ctx = canvas2d.getContext('2d');

function getParams() {
    return {
        type: document.getElementById('apertureType').value,
        lightMode: document.getElementById('lightMode').value,
        lambda: parseFloat(document.getElementById('lambda1').value) * 1e-9, 
        lambda1: parseFloat(document.getElementById('lambda1').value) * 1e-9,
        lambda2: parseFloat(document.getElementById('lambda2').value) * 1e-9,
        lambda1Nm: parseFloat(document.getElementById('lambda1').value),
        lambda2Nm: parseFloat(document.getElementById('lambda2').value),
        z: parseFloat(document.getElementById('z').value),
        a: parseFloat(document.getElementById('a').value) * 1e-6,
        d: parseFloat(document.getElementById('d').value) * 1e-6,
        N: parseInt(document.getElementById('N').value),
        R: parseFloat(document.getElementById('R').value) * 1e-6
    };
}

// --- АНАЛИТИКА ---
function calculateIntensity(u, p, lam) {
    let currentLambda = lam || p.lambda; 
    let k_z = (Math.PI * u) / (currentLambda * p.z);
    
    if (p.type === 'single') {
        return I0 * Math.pow(sinc(k_z * p.a), 2);
    } 
    else if (p.type === 'double') {
        let envelope = Math.pow(sinc(k_z * p.a), 2);
        let interference = Math.pow(Math.cos(k_z * p.d), 2);
        return I0 * 4 * envelope * interference; // Исправлено: умножение на 4 для согласования пиковой энергии 2-х щелей
    } 
    else if (p.type === 'grating') {
        let envelope = Math.pow(sinc(k_z * p.a), 2);
        let arg = k_z * p.d;
        let gratingTerm;
        let sin_arg = Math.sin(arg);
        // Исправлено: безопасная обработка главных максимумов решетки
        if (Math.abs(sin_arg) < 1e-8) {
            gratingTerm = p.N; 
        } else {
            gratingTerm = Math.sin(p.N * arg) / sin_arg;
        }
        return I0 * envelope * (gratingTerm * gratingTerm);
    } 
    else if (p.type === 'circular') {
        let arg = (Math.PI * Math.abs(u) * 2 * p.R) / (currentLambda * p.z);
        if (arg === 0) return I0;
        let val = 2 * besselJ1(arg) / arg;
        return I0 * val * val;
    }
    return 0;
}

// --- ЧИСЛЕННЫЙ РАСЧЕТ: 1D FFT ---
function fft(dir, real, imag) {
    let n = real.length;
    let m = Math.log2(n);
    let j = 0;
    for (let i = 0; i < n - 1; i++) {
        if (i < j) {
            let tr = real[j], ti = imag[j];
            real[j] = real[i]; imag[j] = imag[i];
            real[i] = tr; imag[i] = ti;
        }
        let k = n >> 1;
        while (k <= j) { j -= k; k >>= 1; }
        j += k;
    }

    let c1 = -1.0, c2 = 0.0;
    let l2 = 1;
    for (let l = 0; l < m; l++) {
        let l1 = l2;
        l2 <<= 1;
        let u1 = 1.0, u2 = 0.0;
        for (let j = 0; j < l1; j++) {
            for (let i = j; i < n; i += l2) {
                let i1 = i + l1;
                let t1 = u1 * real[i1] - u2 * imag[i1];
                let t2 = u1 * imag[i1] + u2 * real[i1];
                real[i1] = real[i] - t1;
                imag[i1] = imag[i] - t2;
                real[i] += t1;
                imag[i] += t2;
            }
            let z =  u1 * c1 - u2 * c2;
            u2 = u1 * c2 + u2 * c1;
            u1 = z;
        }
        c2 = Math.sqrt((1.0 - c1) / 2.0);
        if (dir === 1) c2 = -c2;
        c1 = Math.sqrt((1.0 + c1) / 2.0);
    }

    if (dir === -1) {
        for (let i = 0; i < n; i++) {
            real[i] /= n;
            imag[i] /= n;
        }
    }
}

// --- ЧИСЛЕННЫЙ РАСЧЕТ: Метод ASM ---
function calculateASMProfile(p, lambda) {
    const N = 65536; 
    const L = 0.2;   
    const dx = L / N;
    
    let re = new Float64Array(N);
    let im = new Float64Array(N);

    // НОВАЯ ФУНКЦИЯ: Субпиксельное вычисление перекрытия (Антиалиасинг границ)
    // Позволяет щели иметь точную ширину до долей нанометра, устраняя скачки
    function getApertureOverlap(xCenter, width, xCell, dx) {
        let leftCell = xCell - dx / 2;
        let rightCell = xCell + dx / 2;
        let leftSlit = xCenter - width / 2;
        let rightSlit = xCenter + width / 2;
        
        // Ячейка полностью снаружи щели
        if (rightCell <= leftSlit || leftCell >= rightSlit) return 0.0;
        // Ячейка полностью внутри щели
        if (leftCell >= leftSlit && rightCell <= rightSlit) return 1.0;
        
        // Частичное перекрытие (ячейка на границе щели)
        let overlapStart = Math.max(leftCell, leftSlit);
        let overlapEnd = Math.min(rightCell, rightSlit);
        return (overlapEnd - overlapStart) / dx;
    }

    // Заполнение апертуры с субпиксельной точностью
    for (let i = 0; i < N; i++) {
        let x = -L/2 + i * dx;
        let val = 0;
        if (p.type === 'single') {
            val = getApertureOverlap(0, p.a, x, dx);
        } else if (p.type === 'double') {
            val = getApertureOverlap(-p.d/2, p.a, x, dx) + getApertureOverlap(p.d/2, p.a, x, dx);
        } else if (p.type === 'grating') {
            let startX = -((p.N - 1) * p.d) / 2;
            for (let n = 0; n < p.N; n++) {
                val += getApertureOverlap(startX + n * p.d, p.a, x, dx);
            }
        } else if (p.type === 'circular') {
            if (Math.abs(x) <= p.R) val = Math.sqrt(1 - (x/p.R)**2); 
        }
        re[i] = val;
    }

    fft(1, re, im);

    let k = 2 * Math.PI / lambda;
    let df = 1 / L;
    
    let f_limit = (L / 2) / (Math.sqrt(p.z * p.z + (L / 2) * (L / 2)) * lambda);

    for (let i = 0; i < N; i++) {
        let fx = i < N/2 ? i * df : (i - N) * df;
        
        if (Math.abs(fx) > f_limit) {
            re[i] = 0;
            im[i] = 0;
            continue;
        }

        let underSqrt = k*k - 4 * Math.PI*Math.PI * fx*fx;

        if (underSqrt < 0) {
            re[i] = 0; 
            im[i] = 0;
        } else {
            let phase = p.z * Math.sqrt(underSqrt);
            let cosP = Math.cos(phase);
            let sinP = Math.sin(phase);
            
            let newRe = re[i] * cosP - im[i] * sinP;
            let newIm = re[i] * sinP + im[i] * cosP;
            re[i] = newRe; 
            im[i] = newIm;
        }
    }

    fft(-1, re, im);

    let intensities = new Float64Array(N);
    for (let i = 0; i < N; i++) {
        intensities[i] = re[i]*re[i] + im[i]*im[i];
    }

    let maxI = 0;
    let viewLimit = Math.ceil(SCREEN_WIDTH / dx);
    let centerIdx = Math.floor(N / 2);
    
    for (let i = centerIdx - viewLimit; i <= centerIdx + viewLimit; i++) {
        if (i >= 0 && i < N && intensities[i] > maxI) {
            maxI = intensities[i];
        }
    }
    if (maxI === 0) maxI = 1e-10;

    let scaleFactor = 1;
    if (p.type === 'double') scaleFactor = 4;
    else if (p.type === 'grating') scaleFactor = p.N * p.N;

    return function(u) {
        let exactIdx = (u + L/2) / dx;
        let idx1 = Math.floor(exactIdx);
        if (idx1 < 0 || idx1 >= N - 1) return 0;
        
        let frac = exactIdx - idx1;
        let interpolatedI = intensities[idx1] * (1 - frac) + intensities[idx1 + 1] * frac;
        
        return (interpolatedI / maxI) * scaleFactor; 
    };
}
// --- ВСПОМОГАТЕЛЬНАЯ ФУНКЦИЯ: Расчет суммарной интенсивности для маркеров ---
function getAnalyticalIntensity(u, p) {
    if (p.lightMode === 'mono') {
        return calculateIntensity(u, p, p.lambda1);
    } else if (p.lightMode === 'dual') {
        // Для двух длин волн складываем их интенсивности (вес каждой = 1.0)
        return calculateIntensity(u, p, p.lambda1) + calculateIntensity(u, p, p.lambda2);
    } else if (p.lightMode === 'white') {
        // Для белого света суммируем весь спектр с учетом весов [5]
        let step = 10; 
        let count = Math.floor((780 - 380) / step) + 1;
        let sum = 0;
        let weight = 2.5 / count;
        for (let nm = 380; nm <= 780; nm += step) {
            sum += calculateIntensity(u, p, nm * 1e-9) * weight;
        }
        return sum;
    }
    return 0;
}

// --- МАРКЕРЫ С ПРИТЯГИВАНИЕМ И ПОСЛЕДОВАТЕЛЬНОЙ ПЕРЕНУМЕРАЦИЕЙ ---
function getMarkers(p) {
    let max_u = SCREEN_WIDTH / 2;

    // Вспомогательная функция для генерации классических теоретических маркеров
    function generateTheoreticalMarkers(lam) {
        let list = [];
        let addMarker = (u, label, type) => {
            if (Math.abs(u) <= max_u) {
                list.push({ u: u, label: label, type: type });
            }
        };

        if (p.type === 'single') {
            addMarker(0, 'm=0', 'max');
            for (let m = 1; m <= 20; m++) {
                let u_min = (m * lam * p.z) / p.a; 
                addMarker(u_min, `m=${m}`, 'min');
                addMarker(-u_min, `m=-${m}`, 'min');
            }
            let roots = [1.4303, 2.4590, 3.4709, 4.4774, 5.4818, 6.4844, 7.4865];
            for (let i = 0; i < roots.length; i++) {
                let u_val = roots[i] * lam * p.z / p.a;
                addMarker(u_val, 'max', 'max');
                addMarker(-u_val, 'max', 'max');
            }
        } else if (p.type === 'grating' || p.type === 'double') {
            for (let m = -30; m <= 30; m++) {
                let u_max = (m * lam * p.z) / p.d; 
                addMarker(u_max, `m=${m}`, 'max');
            }
            for (let p_idx = -10; p_idx <= 10; p_idx++) {
                if (p_idx === 0) continue;
                addMarker(p_idx * lam * p.z / p.a, 'min (огиб.)', 'min');
            }
        } else if (p.type === 'circular') {
            addMarker(0, 'Центр', 'max');
            let besselRoots = [3.8317, 7.0156, 10.1735, 13.3237, 16.4706, 19.6159];
            for (let i = 0; i < besselRoots.length; i++) {
                let u_val = besselRoots[i] * lam * p.z / (Math.PI * 2 * p.R);
                let label = i === 0 ? '1-й ноль' : `${i+1}-й ноль`;
                addMarker(u_val, label, 'min');
                addMarker(-u_val, label, 'min');
            }
        }
        return list;
    }

    // 1. Собираем теоретические кандидаты для активных длин волн [1]
    let candidates = [];
    if (p.lightMode === 'mono') {
        candidates = generateTheoreticalMarkers(p.lambda1);
    } else if (p.lightMode === 'dual') {
        let markers1 = generateTheoreticalMarkers(p.lambda1);
        let markers2 = generateTheoreticalMarkers(p.lambda2);
        candidates = markers1.concat(markers2); 
    } else if (p.lightMode === 'white') {
        candidates = generateTheoreticalMarkers(580 * 1e-9);
    }

    // 2. Сканируем суммарный профиль для поиска реальных экстремумов
    let N_scan = p.lightMode === 'white' ? 100 : 1000;
    let du = SCREEN_WIDTH / N_scan;
    let intensities = [];
    for (let i = 0; i <= N_scan; i++) {
        let u = -SCREEN_WIDTH / 2 + i * du;
        intensities.push({ u: u, I: getAnalyticalIntensity(u, p) });
    }

    let localMax = [];
    let localMin = [];

    for (let i = 1; i < N_scan; i++) {
        let prev = intensities[i - 1].I;
        let curr = intensities[i].I;
        let next = intensities[i + 1].I;

        if (curr > prev && curr > next) {
            localMax.push(intensities[i]);
        }
        if (curr < prev && curr < next) {
            localMin.push(intensities[i]);
        }
    }

    // Вспомогательная функция притягивания к ближайшему реальному экстремуму
    function snapToExtreme(u, type) {
        let list = (type === 'max') ? localMax : localMin;
        if (list.length === 0) {
            return { u: u, I: getAnalyticalIntensity(u, p) };
        }
        
        let nearest = list[0];
        let minDist = Math.abs(u - nearest.u);
        
        for (let i = 1; i < list.length; i++) {
            let dist = Math.abs(u - list[i].u);
            if (dist < minDist) {
                minDist = dist;
                nearest = list[i];
            }
        }
        
        let maxSnapDistance = SCREEN_WIDTH * 0.10; // Предел притягивания 10% от экрана (4 мм)
        if (minDist <= maxSnapDistance) {
            return { u: nearest.u, I: nearest.I };
        }
        
        return { u: u, I: getAnalyticalIntensity(u, p) };
    }

    // 3. Притягиваем маркеры и исключаем наложения
    let snappedMarkers = [];
    let mergeThreshold = SCREEN_WIDTH * 0.015; // Порог исключения дубликатов (~0.6 мм)

    candidates.forEach(cand => {
        let snapped = snapToExtreme(cand.u, cand.type);
        
        let exists = snappedMarkers.some(m => m.type === cand.type && Math.abs(m.u - snapped.u) < mergeThreshold);
        if (!exists) {
            snappedMarkers.push({ u: snapped.u, I: snapped.I, label: cand.label, type: cand.type });
        }
    });

    // ==========================================
    // ФИНАЛЬНАЯ ПЕРЕНУМЕРАЦИЯ МАКСИМУМОВ ПО ПОРЯДКУ
    // ==========================================
    if (p.type === 'grating' || p.type === 'double') {
        // Отбираем все максимумы, чьи подписи начинаются на 'm='
        let maxMarkers = snappedMarkers.filter(m => m.type === 'max' && m.label.startsWith('m='));
        
        // Находим центральный маркер (ближайший к нулю по координате u)
        let centerMarker = null;
        let minCenterDist = Infinity;
        maxMarkers.forEach(m => {
            let dist = Math.abs(m.u);
            if (dist < minCenterDist) {
                minCenterDist = dist;
                centerMarker = m;
            }
        });

        // Фиксируем центр как m=0
        if (centerMarker) {
            centerMarker.label = 'm=0';
        }

        // Разделяем оставшиеся маркеры на правые и левые относительно центра
        let rightMarkers = maxMarkers.filter(m => m !== centerMarker && m.u > 0);
        let leftMarkers = maxMarkers.filter(m => m !== centerMarker && m.u < 0);

        // Сортируем правые по возрастанию координаты u и нумеруем: m=1, m=2, m=3...
        rightMarkers.sort((a, b) => a.u - b.u);
        rightMarkers.forEach((m, idx) => {
            m.label = `m=${idx + 1}`;
        });

        // Сортируем левые по удалению от центра (возрастанию абсолютного значения |u|) и нумеруем: m=-1, m=-2...
        leftMarkers.sort((a, b) => Math.abs(a.u) - Math.abs(b.u));
        leftMarkers.forEach((m, idx) => {
            m.label = `m=-${idx + 1}`;
        });
    }
    // ==========================================

    return snappedMarkers;
}

const markerPlugin = {
    id: 'markerPlugin',
    afterDatasetsDraw(chart, args, options) {
        const ctx = chart.ctx;
        const xAxis = chart.scales.x;
        const yAxis = chart.scales.y;
        
        let p = getParams();
        let markers = getMarkers(p);

        ctx.save();
        ctx.textAlign = 'center';
        ctx.textBaseline = 'bottom';
        
        let colorBase = chart.data.datasets[0].borderColor; 

        markers.forEach(m => {
            let xVal = m.u * 1000;
            let xPixel = xAxis.getPixelForValue(xVal);
            let yPixel = yAxis.getPixelForValue(m.I);
            
            if (xPixel < xAxis.left || xPixel > xAxis.right) return;

            ctx.beginPath();
            if (m.type === 'max') {
                ctx.font = 'bold 11px sans-serif';
                ctx.fillStyle = colorBase;
                ctx.arc(xPixel, yPixel, 4, 0, 2 * Math.PI);
                ctx.fill();
                ctx.fillText(m.label, xPixel, yPixel - 6);
            } else {
                ctx.fillStyle = '#e74c3c';
                ctx.arc(xPixel, yPixel, 2.5, 0, 2 * Math.PI);
                ctx.fill();
                if (m.label !== '') {
                    ctx.fillStyle = '#666';
                    ctx.font = '9px sans-serif';
                    ctx.fillText(m.label, xPixel, yPixel - 4);
                }
            }
        });
        ctx.restore();
    }
};

// --- ОТРИСОВКА ---
function getIntensityForCoord(u, p, lambdaObj) {
    let ana = calculateIntensity(u, p, lambdaObj.lam);
    let num = lambdaObj.asmFunc(u);
    return { ana, num };
}

function render1D(p, lightData) {
    let num_data = [];
    let ana_data = [];
    let du = SCREEN_WIDTH / POINTS_1D;

    for (let i = 0; i <= POINTS_1D; i++) {
        let u = -SCREEN_WIDTH / 2 + i * du;
        let sumAna = 0, sumNum = 0;
        
        lightData.forEach(ld => {
            sumAna += calculateIntensity(u, p, ld.lam) * ld.weight;
            sumNum += ld.asmFunc(u) * ld.weight;
        });

        num_data.push({ x: u * 1000, y: sumNum });
        ana_data.push({ x: u * 1000, y: sumAna });
    }

    let colorStr = p.lightMode === 'white' ? '#555555' : 
                    p.lightMode === 'dual' ? '#8e44ad' : 
                    `rgb(${waveLengthToRGB(p.lambda1Nm).r}, ${waveLengthToRGB(p.lambda1Nm).g}, ${waveLengthToRGB(p.lambda1Nm).b})`;

    if (!chart) {
        const ctxChart = document.getElementById('chart1d').getContext('2d');
        chart = new Chart(ctxChart, {
            type: 'line',
            data: {
                datasets:[
                    { label: 'Численный расчет ASM (Сплошная)', data: num_data, borderColor: colorStr, borderWidth: 2.5, fill: false, pointRadius: 0, tension: 0.1 },
                    { label: 'Аналитика Фраунгофера (Пунктир)', data: ana_data, borderColor: '#333333', borderDash: [6, 6], borderWidth: 1.5, fill: false, pointRadius: 0, tension: 0.1 }
                ]
            },
            options: {
                responsive: true, maintainAspectRatio: false, animation: false, 
                scales: {
                    x: { type: 'linear', title: { display: true, text: 'Координата на экране u (мм)' }, min: -(SCREEN_WIDTH / 2) * 1000, max: (SCREEN_WIDTH / 2) * 1000, ticks: { stepSize: 2 } },
                    y: { title: { display: true, text: 'Интенсивность (Отн. единицы)' }, min: 0 }
                }
            },
            plugins: [markerPlugin]
        });
    } else {
        chart.data.datasets[0].data = num_data;
        chart.data.datasets[0].borderColor = colorStr;
        chart.data.datasets[1].data = ana_data;
        chart.update();
    }
}

function render2D(p, lightData) {
    let w = canvas2d.width;
    let h = canvas2d.height;
    let imageData = ctx.createImageData(w, h);

    let rowRGB =[];
    for (let x = 0; x < w; x++) {
        let u = -SCREEN_WIDTH/2 + (x / w) * SCREEN_WIDTH;
        let rSum = 0, gSum = 0, bSum = 0;
        
        for (let ld of lightData) {
            let intensity = getIntensityForCoord(u, p, ld).num * ld.weight;
            let bright = Math.pow(intensity, 0.6); 
            rSum += ld.color.r * bright;
            gSum += ld.color.g * bright;
            bSum += ld.color.b * bright;
        }
        
        rowRGB.push({ r: Math.min(255, rSum), g: Math.min(255, gSum), b: Math.min(255, bSum) });
    }

    for (let y = 0; y < h; y++) {
        for (let x = 0; x < w; x++) {
            let r, g, b;
            
            if (p.type === 'circular') {
                let dx = x - w/2; let dy = y - h/2;
                let rad = Math.sqrt(dx*dx + dy*dy);
                let u = (rad / w) * SCREEN_WIDTH;
                let rSum = 0, gSum = 0, bSum = 0;
                for (let ld of lightData) {
                    let intensity = getIntensityForCoord(u, p, ld).num * ld.weight;
                    let bright = Math.pow(intensity, 0.6);
                    rSum += ld.color.r * bright; gSum += ld.color.g * bright; bSum += ld.color.b * bright;
                }
                r = Math.min(255, rSum); g = Math.min(255, gSum); b = Math.min(255, bSum);
            } else {
                r = rowRGB[x].r; g = rowRGB[x].g; b = rowRGB[x].b;
            }
            
            let index = (y * w + x) * 4;
            imageData.data[index] = r; imageData.data[index+1] = g; imageData.data[index+2] = b; imageData.data[index+3] = 255;
        }
    }
    ctx.putImageData(imageData, 0, 0);
}

// --- ГЛАВНАЯ ФУНКЦИЯ ОБНОВЛЕНИЯ ---
function updateAll() {
    let p = getParams();
    let lightData =[];

    if (p.lightMode === 'mono') {
        lightData.push({
            lam: p.lambda1,
            lamNm: p.lambda1Nm,
            color: waveLengthToRGB(p.lambda1Nm),
            weight: 1.0,
            asmFunc: calculateASMProfile(p, p.lambda1)
        });
    } else if (p.lightMode === 'dual') {
        lightData.push({
            lam: p.lambda1,
            lamNm: p.lambda1Nm,
            color: waveLengthToRGB(p.lambda1Nm),
            weight: 1.0,
            asmFunc: calculateASMProfile(p, p.lambda1)
        });
        lightData.push({
            lam: p.lambda2,
            lamNm: p.lambda2Nm,
            color: waveLengthToRGB(p.lambda2Nm),
            weight: 1.0,
            asmFunc: calculateASMProfile(p, p.lambda2)
        });
    } else if (p.lightMode === 'white') {
        let step = 10; 
        let count = Math.floor((780 - 380) / step) + 1;
        for (let nm = 380; nm <= 780; nm += step) {
            lightData.push({
                lam: nm * 1e-9,
                lamNm: nm,
                color: waveLengthToRGB(nm),
                weight: 2.5 / count, 
                asmFunc: calculateASMProfile(p, nm * 1e-9)
            });
        }
    }

    render1D(p, lightData);
    render2D(p, lightData);
}

// --- ИНТЕРФЕЙС И СОБЫТИЯ ---
function updateUI() {
    let type = document.getElementById('apertureType').value;
    let mode = document.getElementById('lightMode').value;
    
    document.getElementById('grp_a').classList.toggle('hidden', type === 'circular');
    document.getElementById('grp_d').classList.toggle('hidden', type === 'single' || type === 'circular');
    document.getElementById('grp_N').classList.toggle('hidden', type !== 'grating');
    document.getElementById('grp_R').classList.toggle('hidden', type !== 'circular');
    
    document.getElementById('grp_lambda1').classList.toggle('hidden', mode === 'white');
    document.getElementById('grp_lambda2').classList.toggle('hidden', mode !== 'dual');

    updateAll();
}

document.getElementById('apertureType').addEventListener('change', updateUI);
document.getElementById('lightMode').addEventListener('change', updateUI);

document.querySelectorAll('input[type="range"]').forEach(input => {
    input.addEventListener('input', (e) => {
        let textElem = document.getElementById('val_' + e.target.id);
        if (textElem) {
            textElem.innerText = e.target.value;
        }
        updateAll();
    });
});

window.onload = () => {
    updateUI();
};