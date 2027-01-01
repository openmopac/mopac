function Controller()
{
}

Controller.prototype.IntroductionPageCallback = function()
{
    var widget = gui.currentPageWidget(); // get the current wizard page
    if (widget != null && installer.isInstaller()) {
        widget.MessageLabel.setText("Welcome to the MOPAC Setup Wizard.\n\n\
MOPAC is a semiempirical quantum chemistry program for molecules and solids. \
It was created by James J. P. Stewart and is now open-source software: https://github.com/openmopac/mopac\n\n\
MOPAC uses one processor core unless told otherwise. For large jobs, add the keyword THREADS=n to use n cores, or THREADS=AUTO to let MOPAC choose.\n\n\
What is new, including changes that affect results: https://github.com/openmopac/mopac/releases\n\
Manual: https://openmopac.net/Manual/"); // set the welcome text

        installer.setDefaultPageVisible(QInstaller.StartMenuSelection, false);
        installer.setDefaultPageVisible(QInstaller.ComponentSelection, false);
    }
}
