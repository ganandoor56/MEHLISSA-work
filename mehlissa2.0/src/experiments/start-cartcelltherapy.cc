/*
 * Copyright (c) 2025 Universität zu Lübeck [WENDT] and Technische Universität Berlin [DEBUS]
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License version 2 as
 * published by the Free Software Foundation;
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307 USA
 *
 * Author: Regine Wendt <regine.wendt@uni-luebeck.de>
 * Author: Lisa Y. Debus <debus@ccs-labs.org>
 */

#include "Simulator.h"
#include "../bloodcircuit/BloodCircuit.h"
#include <iostream>
#include <chrono>
#include <iomanip>
#include <sstream>
//#include "../libs/boost_1_82_0/boost/program_options.hpp"
#include <boost/program_options.hpp>

using namespace std;
using namespace experiments;
using namespace bloodcircuit;
namespace po = boost::program_options;

// Generate timestamp string (YYYYMMDD_HHMMSS)
string getTimestamp() {
    auto now = chrono::system_clock::now();
    auto time_t_now = chrono::system_clock::to_time_t(now);
    auto tm_now = *localtime(&time_t_now);
    
    stringstream ss;
    ss << put_time(&tm_now, "%Y%m%d_%H%M%S");
    return ss.str();
}



int
main (int argc, char *argv[])
{
    try {
        clock_t start, finish;
        // default values
        int numCancerCells;
        int numTumorDNA; // fin
        int numCancerHormone; //fin
        int numCarTCells;
        int numTCells;
        int simulationDuration;
        double simStep;
        double injectionTime;
        int injectionVessel;
        int detectionVessel;
        bool isDeterministic;
        int parallel;
        string simFile;
        string gwFile;
        string inputFile;
        string networkFile;
        string transitionsFile;
        string fingerprintFile;
        string growthModelStr; // "linear", "exponential", "logistic"
        double growthRate;     // kg parameter
        double shrinkageRate;  // d parameter
        double initialTumorSize; // T0 parameter
        double carryingCapacity; // Tmax parameter (for logistic)
        bool useTimestamp;     // whether to use timestamp in filenames

        po::options_description desc("Allowed options");
        desc.add_options()
            //("help", "produce help message") // TODO: add help message
            ("numCancerCells", po::value<int>(&numCancerCells)->default_value(100), "numCancerCells")
            ("numTumorDNA", po::value<int>(&numTumorDNA)->default_value(100), "numTumorDNA") // fin ...tumorDNA
            ("numCancerHormone", po::value<int>(&numCancerHormone)->default_value(100), "numCancerHormone") // fin ...cancerHormone
            ("numCarTCells", po::value<int>(&numCarTCells)->default_value(100), "numCarTCells")
            ("numTCells", po::value<int>(&numTCells)->default_value(100), "numTCells")
            ("simulationStep", po::value<double>(&simStep)->default_value(1), "simulationStep")
            ("simulationDuration", po::value<int>(&simulationDuration)->default_value(100), "simulationDuration")
            ("injectionTime", po::value<double>(&injectionTime)->default_value(20), "injectionTime")
            ("injectionVessel", po::value<int>(&injectionVessel)->default_value(29), "injectionVessel")
            ("detectionVessel", po::value<int>(&detectionVessel)->default_value(23), "detectionVessel")
            ("isDeterministic", po::value<bool>(&isDeterministic)->default_value(true), "isDeterministic")
            ("parallel", po::value<int>(&parallel)->default_value(1), "parallel")
            ("simFile", po::value<string>(&simFile)->default_value("csvnano.csv"), "simFile")
            ("gwFile", po::value<string>(&gwFile)->default_value("gwDetect.csv"), "gwFile")
            ("inputFile", po::value<string>(&inputFile)->default_value("inputLog.csv"), "inputFile")
            ("networkFile", po::value<string>(&networkFile)->default_value("../data/vasculature_transitions95.csv"), "networkFile")
            ("transitionsFile", po::value<string>(&transitionsFile)->default_value("../data/transitions95.csv"), "transitionsFile")
            ("fingerprintFile", po::value<string>(&fingerprintFile)->default_value("../data/fingerprint.csv"), "fingerprintFile")
            ("growthModel", po::value<string>(&growthModelStr)->default_value("linear"), "Growth model: linear, exponential, or logistic")
            ("growthRate", po::value<double>(&growthRate)->default_value(2.0), "Growth rate kg (cells/second)")
            ("shrinkageRate", po::value<double>(&shrinkageRate)->default_value(0.01), "Death rate constant d (1/second)")
            ("initialTumorSize", po::value<double>(&initialTumorSize)->default_value(5.0), "Initial tumor size T0")
            ("carryingCapacity", po::value<double>(&carryingCapacity)->default_value(120.0), "Carrying capacity Tmax (for logistic model)")
            ("useTimestamp", po::value<bool>(&useTimestamp)->default_value(true), "Add timestamp to output filenames")
        ;
        po::variables_map vm;
        po::store(po::parse_command_line(argc, argv, desc), vm);
        po::notify(vm);
        
        // Add timestamp to output files if enabled
        if (useTimestamp) {
            string timestamp = getTimestamp();
            string outputDir = "../output/";
            
            // Insert timestamp before file extension
            simFile = outputDir + growthModelStr + "_" + timestamp + "_sim.csv";
            gwFile = outputDir + growthModelStr + "_" + timestamp + "_gw.csv";
            inputFile = outputDir + growthModelStr + "_" + timestamp + "_input.csv";
            
            cout << "Output files with timestamp " << timestamp << ":" << endl;
            cout << "  simFile: " << simFile << endl;
            cout << "  gwFile: " << gwFile << endl;
            cout << "  inputFile: " << inputFile << endl;
        }
        
        // Parse growth model
        GrowthModelType growthModel;
        if (growthModelStr == "linear") {
            growthModel = LINEAR_SHRINKAGE;
            // Model 2 defaults from paper
            if (growthRate == 2.0 && shrinkageRate == 0.01) {
                cout << "Using Model 2 defaults: kg=2.0, d=0.01" << endl;
            }
        } else if (growthModelStr == "exponential") {
            growthModel = EXPONENTIAL_SHRINKAGE;
            // Model 4 defaults from paper
            if (vm["growthRate"].defaulted()) growthRate = 0.1;
            if (vm["shrinkageRate"].defaulted()) shrinkageRate = 0.01;
            cout << "Using Model 4 defaults: kg=0.1, d=0.01" << endl;
        } else if (growthModelStr == "logistic") {
            growthModel = LOGISTIC_GROWTH;
            // Model 5 defaults from paper
            if (vm["growthRate"].defaulted()) growthRate = 0.1;
            shrinkageRate = 0.0; // no death term in logistic
            carryingCapacity = 120.0;
            cout << "Using Model 5 defaults: kg=0.1, Tmax=120" << endl;
        } else if (growthModelStr == "multi") {
            growthModel = MULTI_MODEL;
            // All three models use their paper defaults
            growthRate = 0.0;      // not used in multi-mode
            shrinkageRate = 0.0;   // not used in multi-mode
            carryingCapacity = 0.0; // not used in multi-mode
            cout << "Using MULTI-MODEL mode: All three models in parallel" << endl;
        } else {
            cerr << "Error: Unknown growth model '" << growthModelStr << "'" << endl;
            cerr << "Valid options: linear, exponential, logistic, multi" << endl;
            return 1;
        }

        BloodCircuit::SetVasculature(networkFile, transitionsFile, fingerprintFile);
        shared_ptr<BloodCircuit> circuit =  BloodCircuit::CancerSimulation(numCancerCells,
                                                                numTumorDNA, //fin
                                                                numCancerHormone, //fin
                                                               numCarTCells,
                                                               numTCells,
                                                               simulationDuration,
                                                               injectionTime,
                                                               injectionVessel, 
                                                               detectionVessel,
                                                               isDeterministic,
                                                               simFile,
                                                               gwFile,
                                                               inputFile);
        
        // Initialize tumor growth model
        circuit->ScheduleCancerCellInjection(growthModel, growthRate, shrinkageRate, 
                                            initialTumorSize, carryingCapacity,
                                            injectionVessel, simulationDuration);
        
        // Create separate printers for multi-model mode
        if (growthModel == MULTI_MODEL && useTimestamp) {
            string timestamp = getTimestamp();
            string outputDir = "../output/";
            
            string linearInput = outputDir + "linear_" + timestamp + "_input.csv";
            string linearSim = outputDir + "linear_" + timestamp + "_sim.csv";
            string linearGw = outputDir + "linear_" + timestamp + "_gw.csv";
            
            string expInput = outputDir + "exponential_" + timestamp + "_input.csv";
            string expSim = outputDir + "exponential_" + timestamp + "_sim.csv";
            string expGw = outputDir + "exponential_" + timestamp + "_gw.csv";
            
            string logInput = outputDir + "logistic_" + timestamp + "_input.csv";
            string logSim = outputDir + "logistic_" + timestamp + "_sim.csv";
            string logGw = outputDir + "logistic_" + timestamp + "_gw.csv";
            
            shared_ptr<Printer> printerLinear = make_shared<Printer>(0, linearSim, linearGw, linearInput);
            shared_ptr<Printer> printerExp = make_shared<Printer>(0, expSim, expGw, expInput);
            shared_ptr<Printer> printerLog = make_shared<Printer>(0, logSim, logGw, logInput);
            
            circuit->SetMultiModelPrinters(printerLinear, printerExp, printerLog);
            
            cout << "Multi-model output files:" << endl;
            cout << "  Linear:      " << linearInput << ", " << linearSim << ", " << linearGw << endl;
            cout << "  Exponential: " << expInput << ", " << expSim << ", " << expGw << endl;
            cout << "  Logistic:    " << logInput << ", " << logSim << ", " << logGw << endl;
        }

        Simulator simulator(parallel, simStep, circuit);
        start = clock();
        simulator.Simulate(simulationDuration);
        finish = clock();
        cout << "Time total: " << simulationDuration << "s " << endl;
        /*cout << numCancerCells << " cancer cells, "
             << numCarTCells << " CAR-T cells, "
             << numTCells  << " T cells -> " << (finish - start) / 1000000
             << "s ------------------------" << endl;
        cout << "Injection Vessel: " << injectionVessel << endl;
        cout << "Injection Time: " << injectionTime << endl; */
  
    } catch (const exception &e) {
        cout << "Exception " << e.what() << endl;
        return 1;
    }
}

