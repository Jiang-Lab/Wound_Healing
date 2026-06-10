from cc3d import CompuCellSetup

from WoundHealing1Steppables import InitializationSteppable
CompuCellSetup.register_steppable(steppable=InitializationSteppable(frequency=1))

from WoundHealing1Steppables import TGFbDynamicsSteppable
CompuCellSetup.register_steppable(steppable=TGFbDynamicsSteppable(frequency=1))

from WoundHealing1Steppables import GrowthSteppable
CompuCellSetup.register_steppable(steppable=GrowthSteppable(frequency=1))

from WoundHealing1Steppables import MitosisSteppable
CompuCellSetup.register_steppable(steppable=MitosisSteppable(frequency=1))

from WoundHealing1Steppables import ResponsiveCellSelectorSteppable
CompuCellSetup.register_steppable(steppable=ResponsiveCellSelectorSteppable(frequency=1))

from WoundHealing1Steppables import FibroblastDifferentiationSteppable
CompuCellSetup.register_steppable(steppable=FibroblastDifferentiationSteppable(frequency=1))

from WoundHealing1Steppables import MyofibroblastSecretionSteppable
CompuCellSetup.register_steppable(steppable=MyofibroblastSecretionSteppable(frequency=1))

from WoundHealing1Steppables import ApoptosisSteppable
CompuCellSetup.register_steppable(steppable=ApoptosisSteppable(frequency=1))

from WoundHealing1Steppables import RandomWalkSteppable
CompuCellSetup.register_steppable(steppable=RandomWalkSteppable(frequency=1))

from WoundHealing1Steppables import WoundMetricsSteppable
CompuCellSetup.register_steppable(steppable=WoundMetricsSteppable(frequency=1))

# from WoundHealing1Steppables import StatsSteppable
# CompuCellSetup.register_steppable(steppable=StatsSteppable(frequency=1))

CompuCellSetup.run()
