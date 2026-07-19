#include <iostream>
#include "funzioni.h"
#include "RNG/random.h"

using namespace std;

int main(){

    Random rnd;
    rnd.Initialize(); //inizializza il generatore numeri casuali

    int scelta; //l'utente sceglie cosa eseguire

    cout << "Scegli cosa eseguire:" << endl;
    cout << "1 -> data blocking media" << endl;
    cout << "2 -> data blocking varianza" << endl;
    cout << "3 -> calcolo chi quadro" << endl;
    cout << "4 -> tutto" << endl; //calcola tutto insieme
    cin >> scelta;
    
    if(scelta == 1){
        db_average(rnd);
    }
    else if(scelta == 2){
        db_variance(rnd);
    }
    else if(scelta == 3){
        chi2(rnd);
    }
    else if(scelta == 4){
        db_average(rnd);
        db_variance(rnd);
        chi2(rnd);
    }
    else{
        cerr << "Scelta non valida" << endl;
        return 1;
    }

    return 0;
}