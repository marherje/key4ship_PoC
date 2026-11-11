cmake_minimum_required(VERSION 3.14)
project(SND_sim)

find_package(DD4hep REQUIRED COMPONENTS DDCore DDG4)
find_package(Gaudi REQUIRED)
find_package(k4FWCore REQUIRED)
find_package(EDM4HEP REQUIRED)
find_package(ROOT REQUIRED COMPONENTS ROOTNTuple Hist)
find_package(Acts 44.3.0 REQUIRED COMPONENTS Core PluginDD4hep)
find_package(k4ActsTracking REQUIRED)

dd4hep_add_plugin(SiPadDetector_plugin SOURCES detector_plugin/SiPadDetector.cpp)
target_link_libraries(SiPadDetector_plugin DD4hep::DDCore)

dd4hep_add_plugin(SiTargetDetector_plugin SOURCES detector_plugin/SiTargetDetector.cpp)
target_link_libraries(SiTargetDetector_plugin DD4hep::DDCore)

dd4hep_add_plugin(EmulsionTargetDetector_plugin SOURCES detector_plugin/EmulsionTargetDetector.cpp)
target_link_libraries(EmulsionTargetDetector_plugin DD4hep::DDCore)

dd4hep_add_plugin(MTCDetector_plugin
  SOURCES
    detector_plugin/MTCDetector.cpp
    detector_plugin/CartesianStripXStereo.cpp
)
target_link_libraries(MTCDetector_plugin DD4hep::DDCore)

dd4hep_add_plugin(SND_SciFiAction_plugin SOURCES simulation/ddg4/SND_SciFiAction.cpp)
target_link_libraries(SND_SciFiAction_plugin DD4hep::DDG4 DD4hep::DDCore)
set_target_properties(SND_SciFiAction_plugin PROPERTIES
    INSTALL_RPATH_USE_LINK_PATH TRUE
)

gaudi_add_module(SND_reco
  SOURCES
    gaudi_source/GeV2MIPConversion.cpp
    gaudi_source/BasicDigitizer.cpp
    gaudi_source/SciFiDigitizer.cpp
    gaudi_source/ContributionInspector.cpp
    gaudi_source/EventWindowSplitter.cpp
    gaudi_source/EventShuffler.cpp
    gaudi_source/EventOverlay.cpp
    gaudi_source/MCParticleAnalyzer.cpp
    gaudi_source/EDM4HEP2RNTuple.cpp
    gaudi_source/ACTSGeoSvc.cpp
    gaudi_source/ACTSProtoTracker.cpp
    gaudi_source/ACTSSequentialTracker.cpp
    gaudi_source/SiTargetMeasConverter.cpp
    gaudi_source/SiPadMeasConverter.cpp
    gaudi_source/MTCSciFiMeasConverter.cpp
  LINK
    Gaudi::GaudiKernel
    k4FWCore::k4FWCore
    EDM4HEP::edm4hep
    podio::podioRootIO
    DD4hep::DDCore
    DD4hep::DDRec
    ROOT::ROOTNTuple
    ROOT::Hist
    Acts::Core
    Acts::PluginDD4hep
    k4ActsTracking::k4ActsTracking
)

 set_target_properties(SND_reco PROPERTIES
    INSTALL_RPATH_USE_LINK_PATH TRUE
    BUILD_RPATH_USE_ORIGIN      TRUE
)
# ACTS's own include directory, from the installation find_package(Acts) found
# (<prefix>/lib64/cmake/Acts -> <prefix>/include), not a release path: the
# install hash changes with every key4hep release.
get_filename_component(_ACTS_PREFIX "${Acts_DIR}/../../.." ABSOLUTE)
target_include_directories(SND_reco PRIVATE ${_ACTS_PREFIX}/include)

# ── SND-PFA ──────────────────────────────────────────────────────────────────
# Particle flow over SiTarget + SiPad + MTC (docs/snd_pfa_plan.md). Its own
# component library, so a PFA stage can be rebuilt without relinking the
# tracking module, and so the two stay independent.
gaudi_add_module(SND_pfa
  SOURCES
    gaudi_source/pfa/SNDCaloHitBuilder.cpp
    gaudi_source/pfa/SNDLayerClusterer.cpp
    gaudi_source/pfa/SNDTruthClusterer.cpp
    gaudi_source/pfa/SNDMuonFinder.cpp
    gaudi_source/pfa/SNDHadronicClusterer.cpp
    gaudi_source/pfa/SNDClusterOnsetFinder.cpp
    gaudi_source/pfa/SNDPFOBuilder.cpp
    gaudi_source/pfa/PFASummaryWriter.cpp
  LINK
    Gaudi::GaudiKernel
    k4FWCore::k4FWCore
    EDM4HEP::edm4hep
    podio::podioRootIO
    DD4hep::DDCore
    DD4hep::DDRec
    ROOT::ROOTNTuple
)

set_target_properties(SND_pfa PROPERTIES
    INSTALL_RPATH_USE_LINK_PATH TRUE
    BUILD_RPATH_USE_ORIGIN      TRUE
)
target_include_directories(SND_pfa PRIVATE gaudi_source/pfa)

install(TARGETS SiPadDetector_plugin SiTargetDetector_plugin MTCDetector_plugin SND_SciFiAction_plugin LIBRARY DESTINATION lib)
install(TARGETS SND_reco LIBRARY DESTINATION lib)
install(TARGETS SND_pfa LIBRARY DESTINATION lib)
