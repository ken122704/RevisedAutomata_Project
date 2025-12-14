#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <set>    
#include <stack>  
#include <sstream> 
#include <limits> 
#include <algorithm> 
#include <cctype>
#include <queue> 
 
#ifdef _WIN32
#include <windows.h>
#endif

using namespace std;

//  GUI HELPER CLASS 
class GUI {
public:
    const string RESET = "\033[0m";
    const string RED = "\033[1;31m";
    const string GREEN = "\033[1;32m";
    const string YELLOW = "\033[1;33m";
    const string BLUE = "\033[1;34m";
    const string CYAN = "\033[1;36m";
    const string MAGENTA = "\033[1;35m";
    const string BOLD = "\033[1m";

    void clearScreen() {
        #ifdef _WIN32
            system("cls");
        #else
            system("clear");
        #endif
    }

    void drawHeader(string title, string color) {
        clearScreen();
        cout << color << "+--------------------------------------------------------+" << RESET << endl;
        cout << color << "|  " << title;
        for(int i=0; i < 56 - (int)title.length(); i++) cout << " "; 
        cout << "|" << RESET << endl;
        cout << color << "+--------------------------------------------------------+" << RESET << endl;
        cout << endl;
    }

    void showPopup(string title, string message, bool isError = false) {
        #ifdef _WIN32
            int icon = isError ? MB_ICONERROR : MB_ICONINFORMATION;
            MessageBoxA(NULL, message.c_str(), title.c_str(), MB_OK | icon);
        #else
            cout << (isError ? RED : GREEN) << "[" << title << "] " << message << RESET << endl;
        #endif
    }

    // MAIN MENU
    void drawMenu() {
        cout << BOLD << "  BIOINFORMATICS SEQUENCE ANALYSIS SYSTEM:" << RESET << endl;
        cout << "  " << MAGENTA << "[1]" << RESET << " NFA: Flexibility Search (With Ambiguity 'N')" << endl;
        cout << "  " << BLUE << "[2]" << RESET << " DFA: Optimized Search (Exact/Deterministic)" << endl;
        cout << "  " << GREEN << "[3]" << RESET << " PDA: RNA Structure Validator (Structural)" << endl;
        cout << "  " << RED << "[4]" << RESET << " Exit System" << endl;
        cout << endl;
        cout << "  " << CYAN << "Enter Choice > " << RESET;
    }
};

//  LOGIC HELPERS
string getDNAAlphabet() {
    return "ACGT"; 
}

string setToString(const set<int>& s) {
    if (s.empty()) return "{}";
    stringstream ss;
    ss << "{";
    auto it = s.begin();
    if(it != s.end()) {
        ss << *it;
        it++;
    }
    for (; it != s.end(); ++it) ss << "," << *it;
    ss << "}";
    return ss.str();
}

bool validateAndClean(string& input, string allowedChars) {
    string clean = "";
    for(char c : input) {
        if (isspace(c)) continue; 
        
        char upper = toupper(c);
        if (allowedChars.find(upper) == string::npos) {
            return false; 
        }
        clean += upper;
    }
    input = clean; 
    return true;
}

//  CLASS 1: NFA SIMULATOR 
class NFASimulator {
private:
    map<pair<int, char>, set<int>> transitionTable;
    set<int> finalStates;
    string pattern;
    GUI gui;

    void buildNFAWithAmbiguity() {
        transitionTable.clear();
        finalStates.clear();
        int m = pattern.length();
        string alphabet = getDNAAlphabet(); 

        for (int i = 0; i < m; ++i) {
            char pChar = pattern[i];
            int currentState = i;
            int nextState = i + 1;
            finalStates.insert(m); 
            
            if (pChar == 'N') {
                for (char x : alphabet) transitionTable[{currentState, x}].insert(nextState);
            } else {
                transitionTable[{currentState, pChar}].insert(nextState);
            }
        }
    }

    void performSubsetConstruction(string genome) {
        cout << endl;
        cout << gui.YELLOW << "--- OPTIMIZATION PHASE: SUBSET CONSTRUCTION ---" << gui.RESET << endl;
        cout << "Converting Non-Deterministic states into Deterministic sets..." << endl;
        
        map<set<int>, int> dfaStateMap;
        map<pair<int, char>, int> dfaTransitions;
        vector<set<int>> dfaStatesList;
        
        queue<set<int>> q;
        int dfaIDCounter = 0;

        set<int> startSet;
        startSet.insert(0);
        
        dfaStateMap[startSet] = dfaIDCounter;
        dfaStatesList.push_back(startSet);
        q.push(startSet);
        dfaIDCounter++;

        cout << "DFA State 0 created from NFA Set {0}" << endl;
        string alphabet = getDNAAlphabet();

        while (!q.empty()) {
            set<int> currentSet = q.front();
            q.pop();
            int currentDfaId = dfaStateMap[currentSet];

            for (char inputChar : alphabet) {
                set<int> nextSet;
                
                for (int nfaState : currentSet) {
                    if (transitionTable.count({nfaState, inputChar})) {
                        set<int> targets = transitionTable[{nfaState, inputChar}];
                        nextSet.insert(targets.begin(), targets.end());
                    }
                }
                
                if (pattern[0] == inputChar || pattern[0] == 'N') nextSet.insert(1);
                nextSet.insert(0);

                if (dfaStateMap.find(nextSet) == dfaStateMap.end()) {
                    dfaStateMap[nextSet] = dfaIDCounter;
                    dfaStatesList.push_back(nextSet);
                    q.push(nextSet);
                    cout << "New DFA State " << dfaIDCounter << " = NFA Set " << setToString(nextSet) << endl;
                    dfaIDCounter++;
                }
                dfaTransitions[{currentDfaId, inputChar}] = dfaStateMap[nextSet];
            }
        }

        cout << gui.YELLOW << "--- OPTIMIZATION COMPLETE ---" << gui.RESET << endl;
        cout << "Running Optimized Search..." << endl;
        cout << gui.BLUE << "--------------------------------------------------------" << gui.RESET << endl;

        int currentDfaState = 0;
        bool foundAny = false;
        
        for (int i = 0; i < genome.length(); ++i) {
            char inputChar = genome[i];
            
            int nextState = 0;
            if (dfaTransitions.count({currentDfaState, inputChar})) {
                nextState = dfaTransitions[{currentDfaState, inputChar}];
            }
            
            cout << "  Base " << i << ": DFA State " << currentDfaState 
                 << " (" << setToString(dfaStatesList[currentDfaState]) << ")"
                 << " --" << inputChar << "--> " << nextState;

            currentDfaState = nextState;

            set<int> nfaComposition = dfaStatesList[currentDfaState];
            if (nfaComposition.count(pattern.length())) {
                cout << gui.GREEN << " [MATCH!]" << gui.RESET;
                foundAny = true;
            }
            cout << endl;
        }
        
        if(foundAny) gui.showPopup("Optimization Result", "Optimized Search Successful!\nMatches found using generated DFA.");
        else gui.showPopup("Optimization Result", "Search Complete. No matches.");
    }

public:
    void simulate(const string& p, const string& text) {
        pattern = p;
        string genome = text;

        if (!validateAndClean(pattern, "ACGTN")) {
            cout << gui.RED << "Error: Invalid Pattern! Use only A, C, G, T, or N." << gui.RESET << endl;
            return;
        }
        if (!validateAndClean(genome, "ACGT")) {
            cout << gui.RED << "Error: Invalid Genome! Use only A, C, G, T." << gui.RESET << endl;
            return;
        }
        if (pattern.empty() || genome.empty()) {
            cout << gui.RED << "Error: Input cannot be empty." << gui.RESET << endl;
            return;
        }

        buildNFAWithAmbiguity();
        
        gui.drawHeader("NFA SIMULATION: Parallel State Tracking", gui.MAGENTA);
        cout << "  Pattern: " << gui.BOLD << pattern << gui.RESET << endl;
        cout << "  Genome:  " << genome << endl;
        cout << "  Logic:   " << gui.MAGENTA << "Tracking multiple states simultaneously." << gui.RESET << endl; 
        cout << "  " << gui.MAGENTA << "--------------------------------------------------------" << gui.RESET << endl;

        set<int> currentStates;
        currentStates.insert(0); 
        bool foundAny = false;

        for (int i = 0; i < genome.length(); ++i) {
            char inputChar = genome[i];
            set<int> nextStates;
            
            for (int state : currentStates) {
                if (transitionTable.count({state, inputChar})) {
                    set<int> transitions = transitionTable.at({state, inputChar});
                    nextStates.insert(transitions.begin(), transitions.end());
                }
            }
            
            if (pattern[0] == inputChar || pattern[0] == 'N') nextStates.insert(1);
            nextStates.insert(0); 

            cout << "  Base " << i << " ('" << inputChar << "'): Active States " << setToString(currentStates) 
                 << " -> " << setToString(nextStates);

            for (int finalState : finalStates) {
                if (nextStates.count(finalState)) {
                    cout << gui.MAGENTA << " [MATCH!]" << gui.RESET;
                    foundAny = true;
                    break;
                }
            }
            cout << endl;
            currentStates = nextStates;
        }

        cout << endl;
        if(foundAny) cout << gui.MAGENTA << "Match Found!" << gui.RESET << endl;
        else cout << "No matches found." << endl;

        cout << endl << "Would you like to OPTIMIZE this NFA using Subset Construction? (y/n): ";
        char optChoice;
        cin >> optChoice;
        if (optChoice == 'y' || optChoice == 'Y') {
            performSubsetConstruction(genome);
        } else {
            gui.showPopup("System", "Returning to menu.");
        }
    }
};

//  CLASS 2: DFA SIMULATOR
class DFASimulator {
private:
    map<pair<int, char>, int> transitionTable;
    int finalState;
    string pattern;
    GUI gui;

    int getLongestPrefixSuffix(const string& text) {
        int m = pattern.length();
        for (int k = min((int)text.length(), m); k >= 1; k--) {
            if (pattern.substr(0, k) == text.substr(text.length() - k)) return k;
        }
        return 0;
    }

    void buildTransitionTable() {
        int m = pattern.length();
        transitionTable.clear();
        finalState = m;
        string alphabet = getDNAAlphabet();

        for (int state = 0; state <= m; ++state) {
            for (char x : alphabet) { 
                string currentPrefix = pattern.substr(0, state);
                string newString = currentPrefix + x;
                int nextState = getLongestPrefixSuffix(newString);
                if (nextState > 0 || state == 0) transitionTable[{state, x}] = nextState;
            }
        }
    }

public:
    void simulate(const string& p, const string& text) {
        pattern = p;
        string genome = text;

        // VALIDATION CHECK
        if (!validateAndClean(pattern, "ACGT")) {
            cout << gui.RED << "Error: Invalid Pattern! Use only A, C, G, T." << gui.RESET << endl;
            return;
        }
        if (!validateAndClean(genome, "ACGT")) {
            cout << gui.RED << "Error: Invalid Genome! Use only A, C, G, T." << gui.RESET << endl;
            return;
        }
        if (pattern.empty() || genome.empty()) {
            cout << gui.RED << "Error: Input cannot be empty." << gui.RESET << endl;
            return;
        }

        buildTransitionTable();
        
        gui.drawHeader("DFA SIMULATION: Optimized Single-Path Search", gui.BLUE);
        cout << "  Pattern: " << gui.BOLD << pattern << gui.RESET << endl;
        cout << "  Genome:  " << genome << endl;
        cout << "  Logic:   " << gui.BLUE << "Deterministic (One state at a time)." << gui.RESET << endl;
        cout << "  " << gui.BLUE << "--------------------------------------------------------" << gui.RESET << endl;

        int currentState = 0;
        int matches = 0;

        for (int i = 0; i < genome.length(); ++i) {
            char inputChar = genome[i];
            
            int nextState = 0;
            if (transitionTable.count({currentState, inputChar})) {
                nextState = transitionTable.at({currentState, inputChar});
            }

            cout << "  Base " << i << " ('" << inputChar << "'): State " << currentState << " -> " << nextState;

            currentState = nextState;

            if (currentState == finalState) {
                matches++;
                cout << gui.GREEN << " [EXACT MATCH!]" << gui.RESET;
            }
            cout << endl;
        }

        cout << endl;
        string msg = "Found " + to_string(matches) + " exact matches for '" + pattern + "'.";
        
        if(matches > 0) gui.showPopup("DFA Result", msg);
        else gui.showPopup("DFA Result", "No matches found.", true);
    }
};

//  CLASS 3: PDA SIMULATOR
class PDASimulator {
private:
    stack<char> pdaStack;
    GUI gui;
    void clearStack() { while (!pdaStack.empty()) pdaStack.pop(); }

public:
    void simulate(const string& text) {
        string sequence = text;

        // VALIDATION CHECK (RNA ONLY)
        if (!validateAndClean(sequence, "ACGU")) {
            cout << gui.RED << "Error: Invalid RNA! Use only A, C, G, U." << gui.RESET << endl;
            return;
        }
        if (sequence.empty()) {
            cout << gui.RED << "Error: Input cannot be empty." << gui.RESET << endl;
            return;
        }

        clearStack();
        bool accepted = true;
        string failReason = "";

        gui.drawHeader("PDA SIMULATION: RNA Structure Validator", gui.GREEN);
        cout << "  Sequence: " << gui.BOLD << sequence << gui.RESET << endl;
        cout << "  " << gui.GREEN << "--------------------------------------------------------" << gui.RESET << endl;

        for (int i = 0; i < sequence.length(); ++i) {
            char input = sequence[i]; 
            
            cout << "  Base '" << input << "': ";

            if (input == 'G' || input == 'A') {
                pdaStack.push(input);
                cout << "PUSH " << input << " \t(Stack Size: " << pdaStack.size() << ")" << endl;
            } 
            else if (input == 'C') {
                if (!pdaStack.empty() && pdaStack.top() == 'G') {
                    pdaStack.pop();
                    cout << "POP G \t(Matches C)" << endl;
                } else {
                    cout << gui.RED << "ERROR!" << gui.RESET << endl;
                    failReason = "Expected G to match C, but found mismatch.";
                    accepted = false; break;
                }
            } else if (input == 'U') {
                if (!pdaStack.empty() && pdaStack.top() == 'A') {
                    pdaStack.pop();
                    cout << "POP A \t(Matches U)" << endl;
                } else {
                    cout << gui.RED << "ERROR!" << gui.RESET << endl;
                    failReason = "Expected A to match U, but found mismatch.";
                    accepted = false; break;
                }
            } else {
                cout << gui.RED << "INVALID CHAR" << gui.RESET << endl;
                failReason = "Invalid RNA character detected.";
                accepted = false; break;
            }
        }

        if (accepted && !pdaStack.empty()) {
            failReason = "Structure incomplete (Stack not empty).";
            accepted = false;
        }

        if (accepted) {
            cout << endl << "  " << gui.GREEN << "RESULT: ACCEPTED (Valid Structure)" << gui.RESET << endl;
            gui.showPopup("PDA Result", "ACCEPTED:\nThe RNA sequence is structurally balanced.", false);
        } else {
            cout << endl << "  " << gui.RED << "RESULT: REJECTED" << gui.RESET << endl;
            gui.showPopup("PDA Result", "REJECTED:\n" + failReason, true);
        }
    }
};

//  MAIN MENU
int main() {
    NFASimulator nfa; // NFA is First
    DFASimulator dfa; 
    PDASimulator pda;
    GUI gui;
    
    int choice = 0;
    string input_pattern, input_text;
    
    auto getInput = [](string prompt) {
        string s;
        cout << "  " << prompt;
        getline(cin, s);
        return s;
    };

    while (true) {
        gui.drawHeader("BIOINFORMATICS & AUTOMATA SIMULATOR", gui.CYAN);
        gui.drawMenu();

        if (!(cin >> choice)) { 
            cin.clear(); cin.ignore(numeric_limits<streamsize>::max(), '\n');
            continue;
        }
        cin.ignore(numeric_limits<streamsize>::max(), '\n'); 

        switch (choice) {
            case 1:
                input_pattern = getInput("Enter Pattern (A,C,G,T or 'N' for Ambiguity Code): ");
                input_text = getInput("Enter Genome Sequence (A,C,G,T only): ");
                nfa.simulate(input_pattern, input_text);
                break;
            case 2:
                input_pattern = getInput("Enter Exact DNA Pattern (A,C,G,T only): ");
                input_text = getInput("Enter Genome Sequence (A,C,G,T only): ");
                dfa.simulate(input_pattern, input_text);
                break;
            case 3:
                input_text = getInput("Enter RNA Sequence (G,C,A,U only): ");
                pda.simulate(input_text);
                break;
            case 4: 
                gui.showPopup("System", "Exiting Simulator. Goodbye!");
                return 0;
            default: 
                gui.showPopup("Error", "Invalid selection. Please try again.", true);
        }
        
        cout << "\n  Press Enter to return to menu...";
        cin.get();
    }
    return 0;
}