// SmogCast - serial baseline (CC425 PDC, Phase 1)
// Forecasts PM2.5 on a grid for 48 hours with a five-point stencil.
//
// Build: g++ -O2 serial.cpp -o serial
//        (macOS / Apple clang: g++ -std=c++17 -O2 serial.cpp -o serial)
// Run:   ./serial                                  (16 members)
//        ./serial 1                                (1 member)
//        ./serial 16 SmogCast_Dataset sample_output

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;

// ---------------------------------------------------------------- 1. input

struct Settings {
    int rows, cols, hours, members, stepsPerHour;
    double cellSize, K, lambda, limit1, limit2, eastInflow;
    double dt;                               // seconds in one time step
};

struct Inputs {
    // one value per cell: index = row * cols + col
    vector<double> startPm, population;
    vector<int> district;
    int districts = 0;
    // one value per hour and cell: index = hour * cells + cell
    vector<double> emission, windU, windV;
    // one value per member and hour: index = member * hours + hour
    vector<double> changeU, changeV;
};

void fail(const string& message) {
    cerr << "Error: " << message << "\n";
    exit(1);
}

// Read all numbers of a CSV file into one long list, row after row (the header line is skipped).
vector<double> readCsv(const string& path) {
    ifstream file(path);
    if (!file) fail("cannot open " + path);
    vector<double> numbers;
    numbers.reserve(filesystem::file_size(path) / 4);     // enough space, so the list never has to grow
    string line;
    getline(file, line);                     // header
    while (getline(file, line)) {
        const char* p = line.data();
        const char* end = p + line.size();
        while (p < end) {
            double x;
#if defined(__cpp_lib_to_chars)
            auto result = from_chars(p, end, x);          // text -> number
            if (result.ec != errc()) fail("bad number in " + path);
            const char* next = result.ptr;
#else
            // macOS libc++ has no from_chars for double, so use strtod there
            char* next_c;
            x = strtod(p, &next_c);
            if (next_c == p) fail("bad number in " + path);
            const char* next = next_c;
#endif
            numbers.push_back(x);
            p = next + 1;                                 // jump over the comma
        }
    }
    return numbers;
}

Settings readSettings(const string& path) {
    ifstream file(path);
    if (!file) fail("cannot open " + path);
    map<string, double> value;
    string line;
    while (getline(file, line)) {            // every line is name=number
        size_t eq = line.find('=');
        if (eq != string::npos) value[line.substr(0, eq)] = stod(line.substr(eq + 1));
    }
    Settings s;
    s.rows = (int)value.at("rows");
    s.cols = (int)value.at("cols");
    s.hours = (int)value.at("hours");
    s.members = (int)value.at("members");
    s.stepsPerHour = (int)value.at("steps_per_hour");
    s.cellSize = value.at("cell_size_m");
    s.K = value.at("diffusion_K_m2_s");
    s.lambda = value.at("decay_lambda_per_s");
    s.limit1 = value.at("threshold_1_ug_m3");
    s.limit2 = value.at("threshold_2_ug_m3");
    s.eastInflow = value.at("east_inflow_ug_m3");
    s.dt = 3600.0 / s.stepsPerHour;
    return s;
}

Inputs readInputs(const string& folder, const Settings& s) {
    int cells = s.rows * s.cols;
    vector<double> start = readCsv(folder + "/initial_conditions.csv");   // row, col, pm25
    vector<double> fixed = readCsv(folder + "/cells_static.csv");         // row, col, district, population
    vector<double> hourly = readCsv(folder + "/hourly_forcing.csv");      // hour, row, col, emission, u, v, ...
    vector<double> wind = readCsv(folder + "/wind_members.csv");          // member, hour, du, dv

    if ((int)start.size() != cells * 3) fail("wrong size of initial_conditions.csv");
    if ((int)fixed.size() != cells * 4) fail("wrong size of cells_static.csv");
    if ((int)hourly.size() != cells * s.hours * 8) fail("wrong size of hourly_forcing.csv");
    if ((int)wind.size() != s.members * s.hours * 4) fail("wrong size of wind_members.csv");

    Inputs in;
    for (int n = 0; n < cells; n++) {
        in.startPm.push_back(start[n * 3 + 2]);
        in.district.push_back((int)fixed[n * 4 + 2]);
        in.population.push_back(fixed[n * 4 + 3]);
        in.districts = max(in.districts, in.district[n] + 1);
    }
    for (int n = 0; n < cells * s.hours; n++) {
        in.emission.push_back(hourly[n * 8 + 3] / 3600.0);                // per hour -> per second
        in.windU.push_back(hourly[n * 8 + 4]);
        in.windV.push_back(hourly[n * 8 + 5]);
    }
    for (int n = 0; n < s.members * s.hours; n++) {
        in.changeU.push_back(wind[n * 4 + 2]);
        in.changeV.push_back(wind[n * 4 + 3]);
    }
    return in;
}
// ---------------------------------------------------------------- 2. model

// The grids have one extra (ghost) cell on every side, so one grid row has cols + 2 values.
// Real cells are rows 1..rows and columns 1..cols. Row 1 is south, column 1 is west.

// Fill the ghost cells before every time step.
void applyBoundary(vector<double>& grid, const vector<double>& u, const Settings& s) {
    int w = s.cols + 2;
    for (int j = 1; j <= s.cols; j++) {
        grid[j] = grid[w + j];                                    // south: copy the edge cell
        grid[(s.rows + 1) * w + j] = grid[s.rows * w + j];        // north: copy the edge cell
    }
    for (int i = 1; i <= s.rows; i++) {
        grid[i * w] = grid[i * w + 1];                            // west: copy the edge cell
        double edgeWind = u[(i - 1) * s.cols + s.cols - 1];
        if (edgeWind < 0)
            grid[i * w + s.cols + 1] = s.eastInflow;              // east: smog blows in
        else
            grid[i * w + s.cols + 1] = grid[i * w + s.cols];      // east: copy the edge cell
    }
}

// One time step: read only from current_grid, write only to next_grid.
void stencilStep(const vector<double>& current_grid, vector<double>& next_grid, const vector<double>& u,
                 const vector<double>& v, const double* emission, const Settings& s) {
    int w = s.cols + 2;
    for (int i = 1; i <= s.rows; i++) {
        for (int j = 1; j <= s.cols; j++) {
            int k = i * w + j;                                    // position in the grids
            int n = (i - 1) * s.cols + (j - 1);                   // position in the input data
            double c = current_grid[k];
            double west = current_grid[k - 1], east = current_grid[k + 1];
            double south = current_grid[k - w], north = current_grid[k + w];

            double diffusion = s.K * (east + west + north + south - 4 * c) / (s.cellSize * s.cellSize);

            // upwind: use the neighbour that the wind comes from
            double advectionX = (u[n] >= 0) ? u[n] * (c - west) / s.cellSize : u[n] * (east - c) / s.cellSize;
            double advectionY = (v[n] >= 0) ? v[n] * (c - south) / s.cellSize : v[n] * (north - c) / s.cellSize;

            double decay = s.lambda * c;

            next_grid[k] = c + s.dt * (diffusion - advectionX - advectionY - decay + emission[n]);
        }
    }
}

// The time step must be small enough, or the result becomes meaningless (formula from the brief).
void checkTimeStep(const Inputs& in, const Settings& s, int members) {
    double maxU = 0, maxV = 0;
    int cells = s.rows * s.cols;
    for (int m = 0; m < members; m++)
        for (int h = 0; h < s.hours; h++)
            for (int n = 0; n < cells; n++) {
                maxU = max(maxU, fabs(in.windU[h * cells + n] + in.changeU[m * s.hours + h]));
                maxV = max(maxV, fabs(in.windV[h * cells + n] + in.changeV[m * s.hours + h]));
            }
    double limit = 0.9 / ((maxU + maxV) / s.cellSize + 4 * s.K / (s.cellSize * s.cellSize));
    printf("Time step         : %.2f s (must be at most %.2f s)\n", s.dt, limit);
    if (s.dt > limit) fail("time step is too large, increase steps_per_hour");
}

double now() {                               // wall-clock time in seconds
    return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();
}

// ---------------------------------------------------------------- 3. main program

int main(int argc, char* argv[]) {
    int members = (argc > 1) ? atoi(argv[1]) : 16;
    string inputFolder = (argc > 2) ? argv[2] : "SmogCast_Dataset";
    string outputFolder = (argc > 3) ? argv[3] : "sample_output";

    double programStart = now();
    Settings s = readSettings(inputFolder + "/config.txt");
    if (members < 1 || members > s.members) fail("members must be between 1 and " + to_string(s.members));
    Inputs in = readInputs(inputFolder, s);
    double readTime = now() - programStart, stencilTime = 0, statisticsTime = 0, writeTime = 0;

    int rows = s.rows, cols = s.cols, cells = rows * cols, w = cols + 2;
    printf("Grid              : %d x %d cells, %d member(s), %d steps each\n", rows, cols, members,
           s.hours * s.stepsPerHour);
    checkTimeStep(in, s, members);

    filesystem::create_directories(outputFolder);
    ofstream districtFile(outputFolder + "/district_hourly.csv");
    ofstream summaryFile(outputFolder + "/summary_hourly.csv");
    ofstream hotspotFile(outputFolder + "/hotspots_hourly.csv");
    if (!districtFile || !summaryFile || !hotspotFile) fail("cannot write to " + outputFolder);
    districtFile.precision(12);
    summaryFile.precision(12);
    hotspotFile.precision(12);
    districtFile << "member,hour,district_id,mean_pm25,max_pm25\n";
    summaryFile << "member,hour,population_exposure,cells_above_limit1,cells_above_limit2\n";
    hotspotFile << "member,hour,rank,row,col,pm25\n";

    vector<double> current_grid((rows + 2) * w), next_grid((rows + 2) * w);
    vector<double> u(cells), v(cells), pm(cells);
    vector<int> order(cells);
    vector<int> membersAbove1(cells, 0), membersAbove2(cells, 0);     // for the probability map
    int top = min(20, cells);

    // 1 km map: every block remembers in how many members it was above each limit
    int mapRows = (int)round(rows * s.cellSize / 1000), mapCols = (int)round(cols * s.cellSize / 1000);
    vector<int> blockCount1(mapRows * mapCols, 0), blockCount2(mapRows * mapCols, 0);

    for (int m = 0; m < members; m++) {
        for (int i = 0; i < rows; i++)                                // starting pollution
            for (int j = 0; j < cols; j++) current_grid[(i + 1) * w + j + 1] = in.startPm[i * cols + j];
        vector<double> highestPm(cells, 0.0);                         // highest hourly value of each cell

        for (int h = 0; h < s.hours; h++) {
            // ---- simulate one hour
            double t0 = now();
            for (int n = 0; n < cells; n++) {                         // wind of this member
                u[n] = in.windU[h * cells + n] + in.changeU[m * s.hours + h];
                v[n] = in.windV[h * cells + n] + in.changeV[m * s.hours + h];
            }
            for (int step = 0; step < s.stepsPerHour; step++) {
                applyBoundary(current_grid, u, s);
                stencilStep(current_grid, next_grid, u, v, &in.emission[h * cells], s);
                swap(current_grid, next_grid);
            }
            double t1 = now();
            stencilTime += t1 - t0;

            // ---- statistics at the end of the hour
            vector<double> sum(in.districts, 0.0), highest(in.districts, 0.0);
            vector<int> count(in.districts, 0);
            double people = 0, peopleTimesPm = 0;
            int above1 = 0, above2 = 0;
            for (int n = 0; n < cells; n++) {
                double c = current_grid[(n / cols + 1) * w + n % cols + 1];
                int d = in.district[n];
                pm[n] = c;
                sum[d] += c;
                count[d]++;
                highest[d] = max(highest[d], c);
                people += in.population[n];
                peopleTimesPm += in.population[n] * c;
                if (c > s.limit1) above1++;
                if (c > s.limit2) above2++;
                highestPm[n] = max(highestPm[n], c);
                order[n] = n;
            }
            // the 20 most polluted cells (equal values: lower cell number first)
            partial_sort(order.begin(), order.begin() + top, order.end(),
                         [&](int a, int b) { return pm[a] != pm[b] ? pm[a] > pm[b] : a < b; });
            double t2 = now();
            statisticsTime += t2 - t1;

            // ---- write the results of this hour
            for (int d = 0; d < in.districts; d++)
                if (count[d] > 0)
                    districtFile << m << ',' << h + 1 << ',' << d << ',' << sum[d] / count[d] << ',' << highest[d] << '\n';
            summaryFile << m << ',' << h + 1 << ',' << peopleTimesPm / people << ',' << above1 << ',' << above2 << '\n';
            for (int r = 0; r < top; r++)
                hotspotFile << m << ',' << h + 1 << ',' << r + 1 << ',' << order[r] / cols << ',' << order[r] % cols
                            << ',' << pm[order[r]] << '\n';
            writeTime += now() - t2;
        }

        // ---- 1 km map: a block uses the highest cell that it touches
        double t3 = now();
        for (int a = 0; a < mapRows; a++)
            for (int b = 0; b < mapCols; b++) {
                int firstRow = (int)(a * 1000 / s.cellSize), lastRow = (int)(((a + 1) * 1000 - 1) / s.cellSize);
                int firstCol = (int)(b * 1000 / s.cellSize), lastCol = (int)(((b + 1) * 1000 - 1) / s.cellSize);
                double highest = 0;
                for (int i = firstRow; i <= min(lastRow, rows - 1); i++)
                    for (int j = firstCol; j <= min(lastCol, cols - 1); j++)
                        highest = max(highest, highestPm[i * cols + j]);
                if (highest > s.limit1) blockCount1[a * mapCols + b]++;
                if (highest > s.limit2) blockCount2[a * mapCols + b]++;
            }
        double t4 = now();
        statisticsTime += t4 - t3;

        // ---- full final grid of member 0: the reference for Phase 2
        if (m == 0) {
            ofstream finalFile(outputFolder + "/final_field.csv");
            finalFile.precision(17);
            double total = 0;
            for (int n = 0; n < cells; n++) {
                total += pm[n];
                finalFile << pm[n] << (n % cols == cols - 1 ? '\n' : ',');
            }
            printf("Final grid sum    : %.17g (member 0)\n", total);
        }
        writeTime += now() - t4;
    }

    // ---- probability = members above the limit / all members
    double t5 = now();
    ofstream mapFile(outputFolder + "/probability_map_1km.csv");
    mapFile << "block_row,block_col,probability_limit1,probability_limit2\n";
    for (int b = 0; b < mapRows * mapCols; b++)
        mapFile << b / mapCols << ',' << b % mapCols << ',' << (double)blockCount1[b] / members << ','
                << (double)blockCount2[b] / members << '\n';
    mapFile.close();
    districtFile.close();
    summaryFile.close();
    hotspotFile.close();
    writeTime += now() - t5;

    printf("Cell updates      : %lld\n", (long long)cells * s.hours * s.stepsPerHour * members);
    printf("Read input        : %.4f s\n", readTime);
    printf("Stencil           : %.4f s\n", stencilTime);
    printf("Statistics        : %.4f s\n", statisticsTime);
    printf("Write results     : %.4f s\n", writeTime);
    printf("Total             : %.4f s\n", now() - programStart);
    return 0;
}
