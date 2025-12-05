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

#include "BloodCircuit.h"

#include "../utils/GlobalTimer.h"
/**
 * This function sets the BloodVessel map of the human body of a female:
 * hight 1.72m, weight 69kg, age 29.
 */

namespace bloodcircuit
{

string BloodCircuit::vasculatureFile;
string BloodCircuit::transitionsFile;
string BloodCircuit::fingerprintFile;

BloodCircuit::BloodCircuit(shared_ptr<Printer> printer)
{
    m_bloodvessels = map<int, shared_ptr<BloodVessel>>();
    this->printer = printer;
    m_growthModel = LINEAR_SHRINKAGE;
    m_kg = 0.0;
    m_d = 0.0;
    m_tumorSize = 0.0;
    m_Tmax = 0.0;
    m_fractionalCells = 0.0;
    m_tumorVesselID = 0;
    ReadInBloodCircuit(vasculatureFile);
    ConnectBloodVessels();
    SetTransitionProbabilities();
    SetFingerprintTimes();
}

BloodCircuit::BloodCircuit(unsigned int numberOfCancerCells,
                               unsigned int numberOfTumorDNA,
                               unsigned int numberOfCancerHormone,
                               unsigned int numberOfCarTCells,
                               unsigned int numberOfTCells,
                               unsigned int injectionVessel,
                               unsigned int detectionVessel,
                               unsigned int injectionTime,
                           shared_ptr<Printer> printer)
{
    m_bloodvessels = map<int, shared_ptr<BloodVessel>>();
    this->printer = printer;
    m_growthModel = LINEAR_SHRINKAGE;
    m_kg = 0.0;
    m_d = 0.0;
    m_tumorSize = 0.0;
    m_Tmax = 0.0;
    m_fractionalCells = 0.0;
    m_tumorVesselID = injectionVessel;
    m_tumorSize_linear = 0.0;
    m_tumorSize_exponential = 0.0;
    m_tumorSize_logistic = 0.0;
    m_fractionalCells_linear = 0.0;
    m_fractionalCells_exponential = 0.0;
    m_fractionalCells_logistic = 0.0;
    ReadInBloodCircuit(vasculatureFile);
    ConnectBloodVessels();
    SetTransitionProbabilities();
    SetFingerprintTimes();
    cout << "detection Vessel: " << detectionVessel << endl;
    SetGatewayVessel(detectionVessel);

    injectionVesselID =
        injectionVessel < m_bloodvessels.size() ? injectionVessel : m_bloodvessels.size() - 1;
    //cout << "injection Vessel: " << injectionVesselID << endl;
    if (m_bloodvessels.size() > 1)
    {
        InjectParticles(0,
                        0,
                        0,
                        numberOfCancerCells,
                        numberOfTumorDNA,
                        numberOfCancerHormone,
                        numberOfTCells,
                        m_bloodvessels[injectionVessel],
                        0);
    }
    AddCarTCellInjectionToVessel(numberOfCarTCells, injectionVessel, injectionTime);
}

BloodCircuit::BloodCircuit(unsigned int numberOfParticles,
                           unsigned int numberOfCollectors,
                           unsigned int numberOfLocators,
                           unsigned int injectionVessel,
                           shared_ptr<Printer> printer,
                           unsigned int particleMode)
{
    // initialise map with bloodvesselinformation
    m_bloodvessels = map<int, shared_ptr<BloodVessel>>();
    this->printer = printer;
    m_growthModel = LINEAR_SHRINKAGE;
    m_kg = 0.0;
    m_d = 0.0;
    m_tumorSize = 0.0;
    m_Tmax = 0.0;
    m_fractionalCells = 0.0;
    m_tumorVesselID = 0;
    ReadInBloodCircuit(vasculatureFile);
    ConnectBloodVessels();
    SetTransitionProbabilities();
    cout << "load CSV - transitions" << endl;
    SetFingerprintTimes();

    injectionVesselID =
        injectionVessel < m_bloodvessels.size() ? injectionVessel : m_bloodvessels.size() - 1;
    if (m_bloodvessels.size() > 1)
    {
        InjectParticles(numberOfParticles,
                        numberOfCollectors,
                        numberOfLocators,
                        0,
                        0,
                        0,
                        0,
                        m_bloodvessels[injectionVesselID],
                        particleMode);
    }
}

shared_ptr<BloodCircuit>
BloodCircuit::BeginSimulation(unsigned int simulationDuration,
                              unsigned int numOfParticles,
                              unsigned int injectionVessel,
                              unsigned int numOfCollectors,
                              unsigned int numOfLocators,
                              unsigned int particleMode,
                              bool isDeterministic)
{
    Randomizer::InitRandomizer(isDeterministic);
    shared_ptr<Printer> printNano = make_shared<Printer>(particleMode);
    // Create the bloodcircuit
    shared_ptr<BloodCircuit> circuit = make_shared<BloodCircuit>(numOfParticles,
                                                                 numOfCollectors,
                                                                 numOfCollectors,
                                                                 injectionVessel,
                                                                 printNano,
                                                                 particleMode);
    // Get the map of the bloodcircuit
    map<int, shared_ptr<BloodVessel>> circuitMap = circuit->GetBloodCircuit();
    if (circuitMap.size() <= 1)
    {
        cout << "Not enough vessels for simulation! Please check " << circuit->vasculatureFile
             << endl;
        return nullptr;
    }
    return circuit;
}

shared_ptr<BloodCircuit>
BloodCircuit::CancerSimulation(unsigned int numCancerCells,
                                unsigned int numTumorDNA,
                                unsigned int numCancerHormone,
                               unsigned int numCarTCells,
                               unsigned int numTCells,
                               unsigned int simulationDuration,
                               unsigned int injectionTime,
                               unsigned int injectionVessel,
                               unsigned int detectionVessel,
                               bool isDeterministic,
                               string simFile,
                               string gwFile,
                               string inputFile)
{
    try
    {
        Randomizer::InitRandomizer(isDeterministic);
        IDCounter::InitIDCounter();
        shared_ptr<Printer> printNano = make_shared<Printer>(0, simFile, gwFile, inputFile);

        // setup bloodcircuit
        shared_ptr<BloodCircuit> circuit = make_shared<BloodCircuit>(numCancerCells,
                                                                    numTumorDNA,
                                                                    numCancerHormone,
                                                                    numCarTCells,
                                                                    numTCells,
                                                                    injectionVessel,
                                                                    detectionVessel,
                                                                    injectionTime,
                                                                     printNano);

        map<int, shared_ptr<BloodVessel>> circuitMap = circuit->GetBloodCircuit();

        if (circuitMap.size() <= 1)
        {
            cout << "Not enough vessels for simulation! Please check " << circuit->vasculatureFile
                 << endl;
            return nullptr;
        }
        return circuit;
    }
    catch (const exception& e)
    {
        cout << "Exception " << e.what() << endl;
        return nullptr;
    }
}

BloodCircuit::~BloodCircuit()
{
    m_bloodvessels.clear();
    printer->~Printer();
}

map<int, shared_ptr<BloodVessel>>
BloodCircuit::GetBloodCircuit()
{
    return m_bloodvessels;
}

Position
BloodCircuit::CalcDirectionVectorNorm(shared_ptr<BloodVessel> m_bloodvessel)
{
    Position start = m_bloodvessel->GetStartPositionBloodVessel();
    Position end = m_bloodvessel->GetStopPositionBloodVessel();
    double x = end.x - start.x;
    double y = end.y - start.y;
    double z = end.z - start.z;
    double vectorLength = sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2));
    x = x / vectorLength;
    y = y / vectorLength;
    z = z / vectorLength;
    return Position(x, y, z);
}

void
BloodCircuit::InjectParticles(int numberOfParticles,
                              int numberOfNanocollectors,
                              int numberOfNanolocators,
                              int numberOfCancerCells,
                              int numberOfTumorDNA,
                              int numberOfCancerHormone,
                              int numberOfTCells,
                              shared_ptr<BloodVessel> bloodvessel,
                              int particleMode = 6)
{
    if (numberOfNanocollectors > numberOfParticles)
    {
        throw runtime_error("Number of Nanocollectors too high");
    }
    if (numberOfNanolocators > numberOfParticles)
    {
        throw runtime_error("Number of Nanolocators too high");
    }

    cout << "Starting first injections" << endl;
    int nanobotGroupSize = 1;
    shared_ptr<RandomStream> distribute_randomly =
        Randomizer::GetNewRandomStream(0, bloodvessel->GetNumberOfStreams());
    Position m_coordinateStart = bloodvessel->GetStartPositionBloodVessel();
    int intervall = (numberOfParticles >= nanobotGroupSize)
                        ? div(numberOfParticles, nanobotGroupSize).quot
                        : numberOfParticles;

    Position m_direction = CalcDirectionVectorNorm(bloodvessel);
    Position directionIntervall = Position(m_direction.x / nanobotGroupSize,
                                           m_direction.y / nanobotGroupSize,
                                           m_direction.z / nanobotGroupSize);
    unsigned int group = 0;
    particleMode = 6; // fin hard coded for cancer simulation
    cout << "---> SWITCH Particle Modes..." << " particleMode: " << particleMode << endl;
    switch (particleMode)
    {
    case 1: // Particle mode LDL Cholesterol
        cout << "---> Particles LDL Cholesterol" << endl;
        // release particles from the liver Organ 36
        for (int i = 1; i <= 100; ++i)
        {
            AddNanoparticle(36, 2.32, 0.2, floor(distribute_randomly->GetValue()));
        }
        break;
    case 2: // Particle mode liquid biopsy breast
        cout << "---> Particles Liquid Biopsy Breast" << endl;
        // release particles from the breast Organ 24
        for (int i = 1; i <= 160000; ++i)
        {
            AddNanoparticle(24, 4.71, 0.01, floor(distribute_randomly->GetValue()));
        }
        break;
        
    case 3: // fin CancerCell injection breast, hard coded
        cout << "---> CancerCells Breast" << endl;
        for (int i = 1; i <= numberOfCancerCells; ++i)
        {
            AddCancerCell(36, floor(distribute_randomly->GetValue()));
        }
        break;

    case 4: // fin CancerCell injection in all three sources
        cout << "---> CancerCells in 24, 36, 100" << endl;
        for (int i = 1; i <= numberOfCancerCells/3; ++i)
            AddCancerCell(24, floor(distribute_randomly->GetValue()));
        for (int i = 1; i <= numberOfCancerCells/3; ++i)
            AddCancerCell(36, floor(distribute_randomly->GetValue()));
        for (int i = 1; i <= numberOfCancerCells/3; ++i)
            AddCancerCell(100, floor(distribute_randomly->GetValue())); // adrenal
        break;

    case 5: //Ver1
             cout << "injection TumorDNA in 24" << endl;
        for (int i = 1; i <= numberOfTumorDNA; ++i)
            {
                AddTumorDNA(24, floor(distribute_randomly->GetValue()));
            }
        cout << "injection CancerCells in 9" << endl;
        for (int i = 1; i <= numberOfCancerCells; ++i)
            {
                AddCancerCell(9, floor(distribute_randomly->GetValue()));
            }

        cout << "injection CancerHormone in 40" << endl;
        for (int i = 1; i <= numberOfCancerHormone; ++i)
            {
                AddCancerHormone(40, floor(distribute_randomly->GetValue()));
            }
        cout << "injection finished" << endl;
            break;
            //---------------------------------------------------------------------------------------------------
    case 6: //Only CancerCells with different growth rates Models
        cout << "Tumor growth model active - no initial bulk injection" << endl;

        /*cout << "injection CancerCells in 40" << endl;
        for (int i = 1; i <= numberOfCancerCells; ++i)
            {
                AddCancerCell(40, floor(distribute_randomly->GetValue()));
            }
        cout << "injection finished" << endl;*/
            break;
    default:
        break;
    }

    // Distribute Nanocollectors at the beginning of the start vessel.
    if (numberOfNanocollectors > 0)
    {
        cout << "---> Collectors" << endl;
        for (int i = 1; i <= numberOfNanocollectors; ++i)
        {
            AddNanocollector(
                floor(distribute_randomly->GetValue()),
                bloodvessel,
                Position(m_coordinateStart.x, m_coordinateStart.y, m_coordinateStart.z),
                i);
        }
    }
    // Distribute Nanolocators at the beginning of the start vessel.
    if (numberOfNanolocators > 0)
    {
        cout << "---> Locators" << endl;
        for (int i = 1; i <= numberOfNanolocators; ++i)
        {
            AddNanolocator(floor(distribute_randomly->GetValue()),
                           bloodvessel,
                           Position(m_coordinateStart.x, m_coordinateStart.y, m_coordinateStart.z),
                           i);
        }
    }
    
    // todo Distribute cancer cells uniformly
    // set duration 500 seconds
    //put a timer 
   if (numberOfCancerCells > 0)
    {
        //cout << "---> Cancer cells" << endl;
        int bloodcircuitSize = m_bloodvessels.size();
        for (int i = 1; i <= numberOfCancerCells; ++i)
        {   
            //This ensures that the cancer cells are distributed evenly and cyclically across all vessels.
            unsigned int vesselID = (i % bloodcircuitSize) + 1;
            //AddCancerCell(vesselID, floor(distribute_randomly->GetValue()));
        }
    } //todo also for tumorDNA.... 
    //maybe not required if I desire to set free CancerCells and TumorDNA from each one source. 
    //biological realistic: In reality, the tumor releases both CancerCells and TumorDNA into the bloodstream from a single source.

    
    // Distribute healthy T cells uniformly
    if (numberOfTCells > 0)
    {
        cout << "---> T cells" << endl;
        int bloodcircuitSize = m_bloodvessels.size();
        cout << "!!! bloodcircuitSize: " << bloodcircuitSize << endl;

        for (int i = 1; i <= numberOfTCells; ++i)
        {
            unsigned int vesselID = (i % bloodcircuitSize) + 1;
            //std::cout << "[DEBUG] Try to add TCell to vesselID=" << vesselID << std::endl;

            AddTCell(vesselID, floor(distribute_randomly->GetValue()));
        }
    }
    // Distribute Particles in groups over the beginning of the start
    // vessel.
    if (numberOfParticles > 0)
    {
        cout << "---> Bots" << endl;
    }
    for (int i = 1; i <= numberOfParticles; ++i)
    {
        group = (i - 1) / intervall;
        AddParticle(floor(distribute_randomly->GetValue()),
                    bloodvessel,
                    Position(m_coordinateStart.x + (directionIntervall.x * group),
                             m_coordinateStart.y + (directionIntervall.y * group),
                             m_coordinateStart.z + (directionIntervall.z * group)));
    }
    // Print Particles in csv-file.
    bloodvessel->PrintParticlesOfVessel();
}

void
BloodCircuit::AddParticle(int streamID, shared_ptr<BloodVessel> bloodvessel, Position location)
{
    shared_ptr<Particle> tempNB = make_shared<Particle>();
    tempNB->SetParticleID(GetNextParticleID());
    tempNB->SetShouldChange(false);
    tempNB->SetPosition(location);
    bloodvessel->AddParticleToStream(streamID, tempNB);
}

void
BloodCircuit::AddNanocollector(int streamID,
                               shared_ptr<BloodVessel> bloodvessel,
                               Position location,
                               int counter)
{
    shared_ptr<Nanocollector> tempNB = make_shared<Nanocollector>();
    tempNB->SetParticleID(GetNextParticleID());
    tempNB->SetShouldChange(false);
    tempNB->SetPosition(location);
    tempNB->SetTargetOrgan(m_fingerprint_organs[counter % 9]);
    bloodvessel->AddParticleToStream(streamID, tempNB);
}

void
BloodCircuit::AddNanolocator(int streamID,
                             shared_ptr<BloodVessel> bloodvessel,
                             Position location,
                             int counter)
{
    shared_ptr<NanoLocator> tempNB = make_shared<NanoLocator>();
    tempNB->SetParticleID(GetNextParticleID());
    tempNB->SetShouldChange(false);
    tempNB->SetPosition(location);
    tempNB->SetTargetOrgan(m_fingerprint_organs[counter % 9]);
    bloodvessel->AddParticleToStream(streamID, tempNB);
}

void
BloodCircuit::AddNanoparticle(unsigned int vesselID,
                              double delay,
                              double detectionRadius,
                              int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<Nanoparticle> tempNP = make_shared<Nanoparticle>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(Position(coordinateVessel.x, coordinateVessel.y, coordinateVessel.z));
    tempNP->SetDelay(delay);
    tempNP->SetDetectionRadius(detectionRadius);
    vessel->AddParticleToStream(streamID, tempNP);
}

/**
 * @brief Adds a new CancerCell to a specified blood vessel and stream.
 *
 * This method creates a new CancerCell, initializes its properties,
 * and adds it to the particle stream of the specified blood vessel.
 *
 * @param vesselID The ID of the blood vessel to which the CancerCell will be added.
 * @param streamID The ID of the stream within the blood vessel where the CancerCell will be placed.
 */
void
BloodCircuit::AddCancerCell(unsigned int vesselID, int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<CancerCell> tempNP = make_shared<CancerCell>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(Position(coordinateVessel.x, coordinateVessel.y, coordinateVessel.z));
    vessel->AddParticleToStream(streamID, tempNP);
}

void BloodCircuit::AddTumorDNA(unsigned int vesselID, int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<TumorDNA> tempNP = make_shared<TumorDNA>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(coordinateVessel);
    vessel->AddParticleToStream(streamID, tempNP);
}

void BloodCircuit::AddCancerHormone(unsigned int vesselID, int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<CancerHormone> tempNP = make_shared<CancerHormone>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(coordinateVessel);
    vessel->AddParticleToStream(streamID, tempNP);
}

void
BloodCircuit::AddTCell(unsigned int vesselID, int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<TCell> tempNP = make_shared<TCell>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(Position(coordinateVessel.x, coordinateVessel.y, coordinateVessel.z));
    vessel->AddParticleToStream(streamID, tempNP);
}

void
BloodCircuit::AddCarTCell(unsigned int vesselID, int streamID)
{
    shared_ptr<BloodVessel> vessel = m_bloodvessels[vesselID];
    Position coordinateVessel = vessel->GetStartPositionBloodVessel();
    shared_ptr<CarTCell> tempNP = make_shared<CarTCell>();
    tempNP->SetParticleID(GetNextParticleID());
    tempNP->SetShouldChange(false);
    tempNP->SetPosition(Position(coordinateVessel.x, coordinateVessel.y, coordinateVessel.z));
    vessel->AddParticleToStream(streamID, tempNP);
}

void
BloodCircuit::AddCarTCellInjectionToVessel(unsigned int numberOfCarTCells,
                                           unsigned int injectionVessel,
                                           unsigned int injectionTime)
{
    cout << "numberOfCarTCells: " <<  numberOfCarTCells << endl;
    cout << "injectionVessel: " << injectionVessel << endl;
    cout << "injectionTime: " << injectionTime << endl;
    if (injectionVessel <= 0)
    {
        throw runtime_error("Cannot inject CAR-T cells into vessel with "
                            "negative ID. Given ID: " +
                            injectionVessel);
    }
    if (numberOfCarTCells == 0)
    {
        return;
    }
    if (numberOfCarTCells < 0)
    {
        throw runtime_error("Cannot inject negative number of CAR-T "
                            "cells. Input number was: " +
                            numberOfCarTCells);
    }
    if (injectionTime < 0)
    {
        throw runtime_error("Cannot inject CAR-T cells at negative time."
                            "Given time: " +
                            injectionTime);
    }
    else if (injectionTime == 0)
    {
        shared_ptr<RandomStream> distribute_randomly =
            Randomizer::GetNewRandomStream(0,
                                           m_bloodvessels[injectionVessel]->GetNumberOfStreams());
        for (unsigned int i = 1; i <= numberOfCarTCells; ++i)
        {
            AddCancerCell(injectionVessel, floor(distribute_randomly->GetValue()));
        }
    }
    else
    {
        m_bloodvessels[injectionVessel]->AddCarTCellInjection(injectionTime,
                                                              injectionVessel,
                                                              numberOfCarTCells);
    }
}

// fin-start
/** 
 * replaced Ptr<Nanobot>, DynamicCast, Vector, Simulator::Now(), UniformRandomVariable, Simulator::Schedule(...),... with pendants of MEHLISSA2.0
 */ 
/**
 * @brief Releases aldosterone from the adrenal glands.
 * TO ASK: where do the numbers 100 and 103 come from?
 * Where do I set Gateway-Vessels in code here? Nescessary to hard code GateWays or command --detectionvessel == 40 is enough?
 * Which command to should be used? Also in BloodVessels 100 and 103 is hard coded. Will it be overwritten with the command lines?
 * 
 * injectionVessel === infection sources 24 = breast, 36 = liver , 40 = Kidney
  detectionVessel === 15 (right arm?)& 23 (Left arm?) (Abbildung man.png sagt das Gegenteil)  and LEFT LEG = 49
    * Will give each sender (24, 36, 40) it's own unique hormene Code or Frequence

    TODO: integrate the nano particle to cover CDMA/FDMA/MDMA?
Start with start with CDMA   … set code in Nanoparticle… hard code or Randomizer? Molecules Tumorcells

 */

//todo: rename to ReleaseHormone to use it!
/*BloodCircuit::ReleaseCortisol()
{
    auto left = m_bloodvessels[49];
    auto rngLeft = Randomizer::GetNewRandomStream(0, left->GetNumberOfStreams());
    cout << "Release Cortisol from adrenal gland (Vessel 40)" << endl;
    // Right adrenal gland (ID 103)
    // Ptr<Bloodvessel> rightAdrenalVein = m_bloodvessels[103];
    // Left adrenal gland (ID 100)
    // Ptr<Bloodvessel> leftAdrenalVein = m_bloodvessels[100];
    //auto right = m_bloodvessels[103];
    // Vector rightAdrenalPos = rightAdrenalVein->GetStartPositionBloodvessel();
    // Vector leftAdrenalPos = leftAdrenalVein->GetStartPositionBloodvessel();
    //auto rngRight = Randomizer::GetNewRandomStream(0, right->GetNumberOfStreams());
    // Ptr<UniformRandomVariable> rngRight = rightAdrenalVein->getRandomObjectBetween(0,
    // rightAdrenalVein->GetNumberOfStreams()); Ptr<UniformRandomVariable> rngLeft =
    // leftAdrenalVein->getRandomObjectBetween(0, leftAdrenalVein->GetNumberOfStreams());

    //int cortisolRightCount = 150;
    int cortisolLeftCount = 200; //test out numbers

    const double now = GlobalTimer::NowInSeconds();

      // Beispiel  CORTISOL

    for (int i = 0; i < cortisolLeftCount; ++i) {
        auto np = std::make_shared<Nanoparticle>();
        np->SetParticleID(GetNextParticleID());
        np->SetShouldChange(false);
        np->SetPosition(left->GetStartPositionBloodVessel());

        np->SetDelay(0.0);
        np->SetDetectionRadius(0.3);

        // NEU: Metadaten, die LogHormoneCounts() erwartet
        //np->SetHormoneType("CORTISOL");
        np->SetInjectionTimeSeconds(now);

        //left->AddParticleToStream(static_cast<int>(std::floor(rngLeft->GetValue())), np);
            int streamID = static_cast<int>(std::floor(rngLeft->GetValue()));
    left->AddParticleToStream(streamID, np);

    // Terminal-Ausgabe für Debug
    std::cout << "[CORTISOL] Injected particle with ID " << np->GetParticleID()
              << " into vessel " << left->GetbloodvesselID()
              << " (stream " << streamID << ")" << std::endl;
    
}
} */
// fin-end

double
BloodCircuit::GetSpeedClassOfBloodVesselType(BloodVesselType type)
{
    if (type == ARTERY)
    {
        return 10.0;
    }
    else if (type == VEIN)
    {
        return 3.7;
    }
    else // if (type == ORGAN)
    {
        return 1.0;
    }
}

void
BloodCircuit::ReadInBloodCircuit(string fileName)
{
    cout << "Loading flow network from: " << fileName << endl;
    std::ifstream infile{fileName};
    if (infile.good())
    {
        try
        {
            std::vector<int> numbers;
            numbers.resize(valuesPerLine);
            std::string buffer;
            std::string line;
            int errorflag = 0;
            // while (infile.good()) {
            while (std::getline(infile, line))
            {
                // cout << line << endl;
                std::stringstream lineStream(line);
                for (auto&& elem : numbers)
                {
                    if (std::getline(lineStream, buffer, ','))
                    {
                        elem = std::stoi(buffer);
                    }
                    else
                    {
                        elem = 0;
                        errorflag = 1;
                    }
                }
                if (errorflag == 0)
                {
                    if (numbers[1] < 3)
                    {
                        AddVesselData(numbers[0],
                                      (BloodVesselType)numbers[1],
                                      Position(numbers[2], numbers[3], numbers[4]),
                                      Position(numbers[5], numbers[6], numbers[7]));
                    }
                }
            }
            cout << "bloodcircuit loaded from " << fileName << endl;
        }
        catch (const exception& e)
        {
            cout << "Exception during bloodcircuit laoding procedure: " << e.what() << endl;
        }
    }
    else
    { // Old way of loading data
        throw runtime_error("NO VALID CSV FILE FOUND! Please provide a valid "
                            "'vasculatures.csv'");
    }
}

void
BloodCircuit::AddVesselData(int id, BloodVesselType type, Position start, Position stop)
{
    shared_ptr<BloodVessel> vessel = make_shared<BloodVessel>();
    vessel->SetBloodVesselID(id);
    vessel->SetBloodVesselType(type);
    vessel->SetStartPositionBloodVessel(start);
    vessel->SetStopPositionBloodVessel(stop);
    vessel->SetVesselWidth(0.25);
    vessel->SetPrinter(printer);
    // Init BloodVessel: Calculate length and angle & velocity.
    vessel->InitBloodstreamLengthAngleAndVelocity(GetSpeedClassOfBloodVesselType(type));
    m_bloodvessels[id] = vessel;
    cout << "New Vessel(" + to_string(id) + "," + to_string(type) + "," + to_string(start.x) + "," +
                to_string(start.y) + "," + to_string(start.z) + "," + to_string(stop.x) + "," +
                to_string(stop.y) + "," + to_string(stop.z) + ")"
         << endl;
}

void
BloodCircuit::InitialiseBloodVessels(int vesseldata[][8], unsigned int count)
{
    for (unsigned int i = 0; i < count; i++)
    {
        AddVesselData(vesseldata[i][0],
                      (BloodVesselType)vesseldata[i][1],
                      Position(vesseldata[i][2], vesseldata[i][3], vesseldata[i][4]),
                      Position(vesseldata[i][5], vesseldata[i][6], vesseldata[i][7]));
    }
}

void
BloodCircuit::ConnectBloodVessels()
{
    unsigned int count = m_bloodvessels.size();
    cout << count << endl;
    // Set Connections between bloodvessels if they have the same start/end
    // coordinates
    cout << "connecting";
    for (unsigned int i = 1; i < count + 1; i++)
    {
        if (!m_bloodvessels.count(i) || !m_bloodvessels[i]) continue;
        unsigned int counter = 0;
        Position origin = m_bloodvessels[i]->GetStartPositionBloodVessel();
        Position end = m_bloodvessels[i]->GetStopPositionBloodVessel();
        // Make sure that inititally all BloodVessels have no Fingerprint
        // Formation Times
        m_bloodvessels[i]->SetFingerprintFormationTime(0);
        for (unsigned int j = 1; j < count + 1; j++)
        {
            if (!m_bloodvessels.count(j) || !m_bloodvessels[j]) continue;
            Position start = m_bloodvessels[j]->GetStartPositionBloodVessel();
            if (end.x == start.x && end.y == start.y && end.z == start.z)
            {
                counter++;
                if (counter == 1)
                {
                    m_bloodvessels[i]->SetNextBloodVessel1(m_bloodvessels[j]);
                }
                else
                {
                    m_bloodvessels[i]->SetNextBloodVessel2(m_bloodvessels[j]);
                }
            }
        }
    }
    cout << " ... done" << endl;
}

void
BloodCircuit::SetTransitionProbabilities()
{
    std::ifstream infile{transitionsFile};
    cout << "loading transitions";
    if (infile.good())
    {
        std::vector<double> numbers;
        numbers.resize(3);
        std::string buffer;
        buffer.reserve(64);
        int errorflag = 0;
        while (infile.good())
        {
            for (auto&& elem : numbers)
            {
                if (std::getline(infile, buffer, ','))
                {
                    elem = std::stod(buffer);
                }
                else
                {
                    elem = 0;
                    errorflag = 1;
                }
            }
            if (errorflag == 0)
            {
                m_bloodvessels[numbers[0]]->SetTransition1(numbers[1]);
                m_bloodvessels[numbers[0]]->SetTransition2(numbers[2]);
            }
        }
        cout << " ... done" << endl;
    }
    else
    { // Old way of loading data
        cout << " ... aborted" << endl;
        cout << "NO VALID CSV FILE FOUND! " << endl;
        cout << "Transitions set to 1 and 0" << endl;
    }
}

void
BloodCircuit::SetFingerprintTimes()
{
    std::ifstream infile{fingerprintFile};
    cout << "loading fingerprint times";
    if (infile.good())
    {
        std::vector<double> numbers;
        numbers.resize(2);
        std::string buffer;
        buffer.reserve(64);
        int errorflag = 0;
        while (infile.good())
        {
            for (auto&& elem : numbers)
            {
                if (std::getline(infile, buffer, ','))
                {
                    elem = std::stod(buffer);
                }
                else
                {
                    elem = 0;
                    errorflag = 1;
                }
            }
            if (errorflag == 0)
            {
                m_bloodvessels[numbers[0]]->SetFingerprintFormationTime(numbers[1]);
                // Make a vector list, with the organs that have a
                // fingerprint
                m_fingerprint_organs.push_back(numbers[0]);
            }
        }
        cout << " ... done" << endl;
    }
    else
    { // Old way of loading data
        cout << " ... aborted" << endl;
        cout << "NO VALID CSV FILE FOUND! " << endl;
        cout << "Fingerprint times not added" << endl;
    }
}

void //fin TODOOOO
BloodCircuit::SetGatewayVessel(int detectionVesselID)
{
    //m_bloodvessels[detectionVesselID]->SetIsGatewayVessel(true);
    //cout << "Set vessel " << detectionVesselID << " as gateway vessel." << endl;

    //or hard coded in ReadInBloodCircuit
    m_bloodvessels[15]->SetIsGatewayVessel(true);
    cout << "Set vessel 15 as gateway vessel." << endl;
    m_bloodvessels[23]->SetIsGatewayVessel(true);
    cout << "Set vessel 23 as gateway vessel." << endl;
    m_bloodvessels[49]->SetIsGatewayVessel(true);
    cout << "Set vessel 49 as gateway vessel." << endl;
}

void
BloodCircuit::PrintStatistics()
{
    int cancerCells = 0;
    int carTCells = 0;
    for (int i = 0; i < m_bloodvessels.size(); i++)
    {
        cancerCells += m_bloodvessels[i]->CountCancerCells();
        carTCells += m_bloodvessels[i]->CountCarTCells();
    }
    cout << "Cancer Cells: " << cancerCells << ", CAR-T Cells: " << carTCells << endl;
}

unsigned int
BloodCircuit::GetNextParticleID()
{
    return IDCounter::GetNextParticleID();
}

void
BloodCircuit::ScheduleCancerCellInjection(GrowthModelType model, double kg, double d, 
                                           double initialSize, double Tmax,
                                           unsigned int vesselID,
                                           unsigned int simulationDuration)
{
    m_growthModel = model;
    m_kg = kg;
    m_d = d;
    m_tumorSize = initialSize;
    m_Tmax = Tmax;
    m_fractionalCells = 0.0;
    m_tumorVesselID = vesselID;
    
    distribute_randomly = Randomizer::GetNewRandomStream(
        0, m_bloodvessels[vesselID]->GetNumberOfStreams());
    
    cout << "=== Tumor Growth Model Initialized ===" << endl;
    switch(m_growthModel) {
        case LINEAR_SHRINKAGE:
            cout << "Model: Linear growth with first-order shrinkage" << endl;
            cout << "Formula: T_{n+1} = T_n + (kg - d·T_n)" << endl;
            break;
        case EXPONENTIAL_SHRINKAGE:
            cout << "Model: Exponential growth with first-order shrinkage" << endl;
            cout << "Formula: T_{n+1} = T_n + (kg·T_n - d·T_n)" << endl;
            break;
        case LOGISTIC_GROWTH:
            cout << "Model: Logistic growth" << endl;
            cout << "Formula: T_{n+1} = T_n + kg·T_n·(1 - T_n/Tmax)" << endl;
            cout << "  Tmax = " << m_Tmax << " (carrying capacity)" << endl;
            break;
        case MULTI_MODEL:
            cout << "Mode: ALL THREE MODELS IN PARALLEL" << endl;
            cout << "  Model 2 (Linear): T_{n+1} = T_n + (kg - d·T_n), kg=2.0, d=0.01" << endl;
            cout << "  Model 4 (Exponential): T_{n+1} = T_n + T_n·(kg - d), kg=0.1, d=0.01" << endl;
            cout << "  Model 5 (Logistic): T_{n+1} = T_n + kg·T_n·(1 - T_n/Tmax), kg=0.1, Tmax=120" << endl;
            // Initialize all three models
            m_tumorSize_linear = initialSize;
            m_tumorSize_exponential = initialSize;
            m_tumorSize_logistic = initialSize;
            m_fractionalCells_linear = 0.0;
            m_fractionalCells_exponential = 0.0;
            m_fractionalCells_logistic = 0.0;
            break;
    }
    cout << "  kg = " << m_kg << " (growth rate)" << endl;
    cout << "  d = " << m_d << " (death rate)" << endl;
    cout << "  T0 = " << m_tumorSize << " (initial tumor size)" << endl;
    cout << "  Vessel ID = " << m_tumorVesselID << endl;
}

void
BloodCircuit::SetMultiModelPrinters(shared_ptr<Printer> linear, 
                                   shared_ptr<Printer> exponential, 
                                   shared_ptr<Printer> logistic)
{
    printer_linear = linear;
    printer_exponential = exponential;
    printer_logistic = logistic;
    cout << "Multi-model printers configured" << endl;
}

// This method should be called at each simulation time step
void
BloodCircuit::UpdateCancerCellInjection(double dt)
{
    double currentTime = GlobalTimer::NowInSeconds();
    double deltaT = 0.0;
    
    // Calculate growth increment based on selected model
    switch(m_growthModel) {
        case LINEAR_SHRINKAGE:
            // Model 2: T_{n+1} = T_n + (kg - d·T_n)
            deltaT = m_kg - (m_d * m_tumorSize);
            break;
            
        case EXPONENTIAL_SHRINKAGE:
            // Model 4: T_{n+1} = T_n + (kg·T_n - d·T_n)
            // Simplified: T_{n+1} = T_n + T_n·(kg - d)
            deltaT = m_tumorSize * (m_kg - m_d);
            break;
            
        case LOGISTIC_GROWTH:
            // Model 5: T_{n+1} = T_n + kg·T_n·(1 - T_n/Tmax)
            if (m_Tmax > 0) {
                deltaT = m_kg * m_tumorSize * (1.0 - m_tumorSize / m_Tmax);
            }
            break;
            
        case MULTI_MODEL:
            // Run all three models in parallel
            UpdateMultiModel(currentTime);
            return; // Multi-model has its own injection logic
    }
    
    if (deltaT <= 0) {
        cout << "Tumor growth stopped (ΔT <= 0) at t=" << currentTime << "s" << endl;
        return;
    }
    
    // Update tumor size for next time step: T_{n+1} = T_n + ΔT
    m_tumorSize += deltaT;
    
    // Accumulate fractional cells (can't inject 0.5 cells)
    m_fractionalCells += deltaT;
    
    // Inject only whole cells, rest remains in accumulator
    int wholeCells = static_cast<int>(m_fractionalCells);
    m_fractionalCells -= wholeCells;
    
    if (wholeCells > 0) {
        for (int i = 0; i < wholeCells; ++i) {
            AddCancerCell(m_tumorVesselID, 
                         floor(distribute_randomly->GetValue()));
        }
        
        // Log injection to CSV
        printer->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
        
        // t=455s: Injected 1 CancerCells (ΔT=0.0201395, T_n=198.006)
        cout << "t=" << currentTime << "s: Injected " << wholeCells 
             << " CancerCells (ΔT=" << deltaT 
             << ", T_n=" << m_tumorSize << ")" << endl;
    }
}

// Multi-model mode: Run all three growth models in parallel
void
BloodCircuit::UpdateMultiModel(double currentTime)
{
    // Model 2: Linear (kg=2.0, d=0.01) or kg = 10.0 for up tp 1000 cells released
    double deltaT_linear = 10.2 - (0.01 * m_tumorSize_linear);
    if (deltaT_linear > 0) {
        m_tumorSize_linear += deltaT_linear;
        m_fractionalCells_linear += deltaT_linear;
        
        int wholeCells = static_cast<int>(m_fractionalCells_linear);
        m_fractionalCells_linear -= wholeCells;
        
        if (wholeCells > 0) {
            for (int i = 0; i < wholeCells; ++i) {
                AddCancerCell(m_tumorVesselID, floor(distribute_randomly->GetValue()));
            }
            if (printer_linear) {
                printer_linear->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            }
            printer->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            cout << "[LINEAR] t=" << currentTime << "s: " << wholeCells 
                 << " cells (T=" << m_tumorSize_linear << ")" << endl;
        }
    }
    
    // Model 4: Exponential (kg=0.1, d=0.01) maybe change kg for early mass release fo cells
    double deltaT_exp = m_tumorSize_exponential * (0.1 - 0.01);
    if (deltaT_exp > 0) {
        m_tumorSize_exponential += deltaT_exp;
        m_fractionalCells_exponential += deltaT_exp;
        
        int wholeCells = static_cast<int>(m_fractionalCells_exponential);
        m_fractionalCells_exponential -= wholeCells;
        
        if (wholeCells > 0) {
            for (int i = 0; i < wholeCells; ++i) {
                AddCancerCell(m_tumorVesselID, floor(distribute_randomly->GetValue()));
            }
            if (printer_exponential) {
                printer_exponential->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            }
            printer->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            cout << "[EXPONENTIAL] t=" << currentTime << "s: " << wholeCells 
                 << " cells (T=" << m_tumorSize_exponential << ")" << endl;
        }
    }
    
    // Model 5: Logistic (kg=0.1, Tmax=120) ... here max release 104 cells, change tmax
    double deltaT_logistic = 0.1 * m_tumorSize_logistic * (1.0 - m_tumorSize_logistic / 1200.0);
    if (deltaT_logistic > 0) {
        m_tumorSize_logistic += deltaT_logistic;
        m_fractionalCells_logistic += deltaT_logistic;
        
        int wholeCells = static_cast<int>(m_fractionalCells_logistic);
        m_fractionalCells_logistic -= wholeCells;
        
        if (wholeCells > 0) {
            for (int i = 0; i < wholeCells; ++i) {
                AddCancerCell(m_tumorVesselID, floor(distribute_randomly->GetValue()));
            }
            if (printer_logistic) {
                printer_logistic->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            }
            printer->LogCancerCellInjection(currentTime, m_tumorVesselID, wholeCells);
            cout << "[LOGISTIC] t=" << currentTime << "s: " << wholeCells 
                 << " cells (T=" << m_tumorSize_logistic << ")" << endl;
        }
    }
}
} // namespace bloodcircuit
