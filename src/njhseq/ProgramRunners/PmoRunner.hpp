#pragma once
//
//  PmoRunner.hpp
//
//  Programs for working with whole PMO files, add as a ring to give a program these operations
//

#include "njhseq/programUtils/seqSetUp.hpp"
#include <njhcpp/progutils.h>

namespace njhseq {

class PmoRunner : public njh::progutils::ProgramRunner {
 public:
  PmoRunner();

  static int mergePmos(const njh::progutils::CmdArgs & inputCommands);
  static int addSpecimenMetaToPmo(const njh::progutils::CmdArgs & inputCommands);
  static int addTargetGenomeInfoToPmo(const njh::progutils::CmdArgs & inputCommands);
  static int validatePmo(const njh::progutils::CmdArgs & inputCommands);

  //subset a PMO
  static int extractPmoWithSelectSpecimenNames(const njh::progutils::CmdArgs & inputCommands);
  static int extractPmoWithSelectLibrarySampleNames(const njh::progutils::CmdArgs & inputCommands);
  static int extractPmoWithSelectTargets(const njh::progutils::CmdArgs & inputCommands);
  static int extractPmoWithSelectedMeta(const njh::progutils::CmdArgs & inputCommands);
  static int extractPmoWithReadFilter(const njh::progutils::CmdArgs & inputCommands);

  //what's in a PMO
  static int listPmoSpecimenMetaFields(const njh::progutils::CmdArgs & inputCommands);
  static int listPmoLibrarySamplesPerSpecimen(const njh::progutils::CmdArgs & inputCommands);
  static int countPmoSpecimenMeta(const njh::progutils::CmdArgs & inputCommands);
  static int countPmoTargetsPerLibrarySample(const njh::progutils::CmdArgs & inputCommands);
  static int countPmoLibrarySamplesPerTarget(const njh::progutils::CmdArgs & inputCommands);
  static int countPmoTargetsPerPanel(const njh::progutils::CmdArgs & inputCommands);

  //tables from a PMO
  static int extractPmoAlleleTable(const njh::progutils::CmdArgs & inputCommands);
  static int extractPmoPanelInserts(const njh::progutils::CmdArgs & inputCommands);
  static int exportPmoSectionTable(const njh::progutils::CmdArgs & inputCommands);
  static int exportPmoToTables(const njh::progutils::CmdArgs & inputCommands);
};

}  // namespace njhseq
